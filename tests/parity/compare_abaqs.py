#!/usr/bin/env python3
"""Differential comparison of two ABAQS runs (upstream Java vs abaqs-py).

Compares the two-block result table from upstream ABAQS v1.1.0
(d10ff7d) ("before filtering" and "after filtering"), and, when given, the
intermediate files and per-model decisions:

  result table       every row of both blocks. Tier 1: same printed value.
                     Tier 2: integers equal, factors within --tol.
  --*-vo DIR         bins.tsv and computations.tsv written with -vo;
                     numbers within --vo-tol (default 1e-9).
  --*-log FILE       verbose logs (-v); the sets of TE mRNA ids, incomplete
                     mRNA ids and isoform groups must be identical per pass.
  --*-og FILE        annotation written with -og; the sets of retained mRNA
                     (transcript) ids must be identical.

--expect-busco-diff (fixed BUSCO string vs compleasm, both abaqs-py): the
BUSCO factors and the ABAQS score are reported but do not count.

Writes one report with both raw outputs and the comparison table.

Exit code:
  0  every compared item passes (Tier 2 for the table; Tier 1 with --strict)
  1  something differs or is missing
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parity_events as pe  # noqa: E402

BUSCO_INFO_KEYS = {"BUSCO duplicated factor", "BUSCO complete factor", "ABAQS score"}


def _delta(key: str, av: str, bv: str) -> str:
    try:
        if key in pe.INTEGER_ROWS:
            return f"{int(bv.replace(',', '')) - int(av.replace(',', '')):+d}"
        return f"{float(bv) - float(av):+.4f}"
    except ValueError:
        return ""


def _tier2(key: str, av: str, bv: str, tol: float) -> bool:
    try:
        if key in pe.INTEGER_ROWS:
            return int(av.replace(",", "")) == int(bv.replace(",", ""))
        fa, fb = float(av), float(bv)
        if fa != fa and fb != fb:        # both NaN
            return True
        return abs(fa - fb) <= tol
    except ValueError:
        return False


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome", default="")
    ap.add_argument("--java", required=True, help="result table A")
    ap.add_argument("--python", required=True, help="result table B")
    ap.add_argument("--label-a", default="java")
    ap.add_argument("--label-b", default="python")
    ap.add_argument("--report", required=True)
    ap.add_argument("--tol", type=float, default=1e-4)
    ap.add_argument("--vo-tol", type=float, default=1e-9)
    ap.add_argument("--java-vo", help="folder A written with -vo")
    ap.add_argument("--python-vo", help="folder B written with -vo")
    ap.add_argument("--java-log", help="verbose log A (-v)")
    ap.add_argument("--python-log", help="verbose log B (-v)")
    ap.add_argument("--java-og", help="filtered annotation A (-og)")
    ap.add_argument("--python-og", help="filtered annotation B (-og)")
    ap.add_argument("--java-secs", default="?")
    ap.add_argument("--python-secs", default="?")
    ap.add_argument("--strict", action="store_true",
                    help="require Tier 1 (same printed values) for exit 0")
    ap.add_argument("--expect-busco-diff", action="store_true",
                    help="report BUSCO factors and ABAQS score without counting them")
    a = ap.parse_args()

    text_a = Path(a.java).read_text(encoding="utf-8")
    text_b = Path(a.python).read_text(encoding="utf-8")
    blocks_a, blocks_b = pe.parse_result_blocks(text_a), pe.parse_result_blocks(text_b)

    rows = []
    tier1_ok = tier2_ok = True
    for block in ("before", "after"):
        for key in pe.ALL_ROWS:
            av, bv = blocks_a[block].get(key), blocks_b[block].get(key)
            info = a.expect_busco_diff and key in BUSCO_INFO_KEYS
            if av is None or bv is None:
                rows.append((block, key, av or "<missing>", bv or "<missing>", "MISSING", "MISSING", ""))
                if not info:
                    tier1_ok = tier2_ok = False
                continue
            t1 = av == bv
            t2 = _tier2(key, av, bv, a.tol)
            if not info:
                tier1_ok = tier1_ok and t1
                tier2_ok = tier2_ok and t2
            rows.append((block, key, av, bv,
                         "INFO" if info else ("OK" if t1 else "DIFF"),
                         "INFO" if info else ("OK" if t2 else "DIFF"),
                         _delta(key, av, bv)))

    extra = []            # (name, list of differences) for the optional checks
    if a.java_vo and a.python_vo:
        for name, compare in (("bins.tsv", pe.compare_bins_text),
                              ("computations.tsv", pe.compare_computations_text)):
            fa, fb = Path(a.java_vo) / name, Path(a.python_vo) / name
            if not fa.exists() or not fb.exists():
                extra.append((name, [f"{name}: missing in {'A' if not fa.exists() else 'B'}"]))
            else:
                extra.append((name, compare(fa.read_text(), fb.read_text(), a.vo_tol)))
    if a.java_log and a.python_log:
        ev_a = set(pe.parse_java_log(Path(a.java_log).read_text(errors="replace")))
        ev_b = set(pe.parse_java_log(Path(a.python_log).read_text(errors="replace")))
        for kind, title in (("te", "TE mRNA ids"), ("incomplete", "incomplete mRNA ids"),
                            ("isoform", "isoform groups")):
            ka = {e for e in ev_a if e[1] == kind}
            kb = {e for e in ev_b if e[1] == kind}
            diffs = [f"only in {a.label_a}: pass {p} [{i}] {d[:60]}" for p, _k, i, d in sorted(ka - kb)[:20]]
            diffs += [f"only in {a.label_b}: pass {p} [{i}] {d[:60]}" for p, _k, i, d in sorted(kb - ka)[:20]]
            if len(ka ^ kb) > len(diffs):
                diffs.append(f"... {len(ka ^ kb)} differences in total")
            extra.append((f"{title} ({len(ka)} vs {len(kb)})", diffs))
    if a.java_og and a.python_og:
        ids_a, ids_b = set(pe.retained_mrna_ids(a.java_og)), set(pe.retained_mrna_ids(a.python_og))
        diffs = [f"only in {a.label_a}: {i}" for i in sorted(ids_a - ids_b)[:20]]
        diffs += [f"only in {a.label_b}: {i}" for i in sorted(ids_b - ids_a)[:20]]
        extra.append((f"retained mRNA ids in -og ({len(ids_a)} vs {len(ids_b)})", diffs))
    extra_ok = all(not diffs for _name, diffs in extra)

    if a.expect_busco_diff:
        if tier2_ok and extra_ok:
            verdict, code = ("PASS: non-BUSCO metrics identical; BUSCO factors and ABAQS "
                             "score differ as expected (compleasm vs fixed string)"), 0
        else:
            verdict, code = f"FAIL: a non-BUSCO metric differs beyond tol={a.tol}", 1
    elif not extra_ok:
        verdict, code = "FAIL: intermediate files or per-model decisions differ", 1
    elif tier1_ok:
        verdict, code = "PASS: every row of both blocks is identical as printed (Tier 1)", 0
    elif tier2_ok:
        verdict = ("FAIL: printed values differ in strict mode" if a.strict else
                   f"PASS within tol={a.tol} (Tier 2); some printed values differ")
        code = 1 if a.strict else 0
    else:
        verdict, code = f"FAIL: numeric difference beyond tol={a.tol}", 1

    w = max(len(k) for k in pe.ALL_ROWS)
    la, lb = a.label_a, a.label_b
    out = [f"# ABAQS comparison report   genome={a.genome}",
           f"# {la}={a.java_secs}s  {lb}={a.python_secs}s   tol={a.tol}"
           + ("   mode=expect-busco-diff" if a.expect_busco_diff else ""),
           "", f"=== {la.upper()} OUTPUT ===", text_a.rstrip("\n"),
           "", f"=== {lb.upper()} OUTPUT ===", text_b.rstrip("\n"),
           "", "=== COMPARISON ===",
           f"block \t{'metric'.ljust(w)}\t{la:>14}\t{lb:>14}\t{'delta':>9}\tT1\tT2"]
    for block, key, av, bv, s1, s2, dl in rows:
        out.append(f"{block:6s}\t{key.ljust(w)}\t{av:>14}\t{bv:>14}\t{dl:>9}\t{s1}\t{s2}")
    for name, diffs in extra:
        out.append("")
        out.append(f"=== {name}: {'OK' if not diffs else 'DIFF'} ===")
        out.extend(diffs[:50])
    out += ["", f"VERDICT: {verdict}"]

    text = "\n".join(out) + "\n"
    Path(a.report).write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return code


if __name__ == "__main__":
    sys.exit(main())
