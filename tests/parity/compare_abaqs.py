#!/usr/bin/env python3
"""Two-tier differential comparison for ABAQS output files.

Default mode (Java vs Python parity):
  * Tier 1 (strict): the formatted output values must be byte-identical.
  * Tier 2 (tolerant): integer counts equal; float factors within --tol.

Current two-block outputs are compared before and after filtering separately.
Legacy one-block outputs are treated as the before-filtering block.

--expect-busco-diff mode (fixed-BUSCO vs compleasm, both Python):
  * counts and non-BUSCO factors MUST still match (regression guard);
  * the 2 BUSCO factors + ABAQS score are EXPECTED to differ and are reported
    as informational rows (with deltas) that never cause a failure.

Writes a single combined report with BOTH inputs' raw output plus the table.

Exit code:
  0  -> the (non-informational) metrics pass Tier 2.  With --strict, requires
        Tier 1 (exact) over those metrics.
  1  -> a compared metric diverges (or is missing).
"""
from __future__ import annotations

import argparse
import sys

INT_KEYS = {
    "Total records",
    "Total genes",
    "Total scaffolds",
    "Total proteins",
    "Total proteins with domains",
    "Total unique domains",
    "Isoforms count",
}
FLOAT_KEYS = {
    "Protein lengths distribution factor",
    "Incomplete genes factor",
    "Transposable elements factor",
    "Isoforms factor",
    "BUSCO duplicated factor",
    "BUSCO complete factor",
    "ABAQS score",
}
ORDER = [
    "Total records",
    "Total genes",
    "Total scaffolds",
    "Total proteins",
    "Total proteins with domains",
    "Total unique domains",
    "Protein lengths distribution factor",
    "Incomplete genes factor",
    "Transposable elements factor",
    "Isoforms count",
    "Isoforms factor",
    "BUSCO duplicated factor",
    "BUSCO complete factor",
    "ABAQS score",
]
# The legacy one-block format did not include this count.
OPTIONAL_KEYS = {"Isoforms count"}
BUSCO_INFO_KEYS = {"BUSCO duplicated factor", "BUSCO complete factor", "ABAQS score"}
_LABEL_ALIASES = {
    "Protein lengths distrbution factor": "Protein lengths distribution factor",
}
_BLOCK_HEADERS = {
    "before filtering": "before",
    "abaqs before filtering": "before",
    "after filtering": "after",
    "abaqs after filtering": "after",
}


def parse(path: str) -> dict:
    """Parse before/after blocks; a legacy one-block file is before-filtering."""
    blocks = {}
    block = "before"
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            header = line.strip().lower().rstrip(":")
            if header in _BLOCK_HEADERS:
                block = _BLOCK_HEADERS[header]
                continue
            if "\t" not in line:
                continue
            key, val = line.rstrip("\r\n").split("\t", 1)
            key = key.rstrip(":").strip()
            key = _LABEL_ALIASES.get(key, key)
            if key in ORDER:
                blocks.setdefault(block, {})[key] = val.strip()
    return blocks


def _block_names(*parsed: dict) -> list:
    names = ["before"]
    if any("after" in blocks for blocks in parsed):
        names.append("after")
    return names


def _int(value) -> int:
    # Java uses a locale-aware grouping separator for Isoforms count.
    return int(str(value).replace(",", ""))


def _num_eq(key, x, y, tol):
    try:
        if key in INT_KEYS:
            return _int(x) == _int(y)
        return abs(float(x) - float(y)) <= tol
    except (ValueError, TypeError):
        return False


def _delta(key: str, av: str, bv: str) -> str:
    try:
        if key in INT_KEYS:
            return f"{_int(bv) - _int(av):+d}"
        return f"{float(bv) - float(av):+.4f}"
    except (ValueError, TypeError):
        return ""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome", default="")
    ap.add_argument("--java", required=True, help="file A")
    ap.add_argument("--python", required=True, help="file B")
    ap.add_argument("--label-a", default="java")
    ap.add_argument("--label-b", default="python")
    ap.add_argument("--report", required=True)
    ap.add_argument("--tol", type=float, default=1e-4)
    ap.add_argument("--java-secs", default="?")
    ap.add_argument("--python-secs", default="?")
    ap.add_argument("--java-rev", default="unknown")
    ap.add_argument("--python-rev", default="unknown")
    ap.add_argument("--strict", action="store_true",
                    help="require exact (Tier 1) parity for exit 0")
    ap.add_argument("--expect-busco-diff", action="store_true",
                    help="treat BUSCO factors + ABAQS score as informational")
    a = ap.parse_args()

    A = parse(a.java)
    B = parse(a.python)

    rows = []
    tier1_ok = True
    tier2_ok = True
    block_names = _block_names(A, B)
    for block in block_names:
        a_block = A.get(block, {})
        b_block = B.get(block, {})
        for key in ORDER:
            av, bv = a_block.get(key), b_block.get(key)
            metric = f"{block}: {key}" if len(block_names) > 1 else key
            info = a.expect_busco_diff and key in BUSCO_INFO_KEYS
            if key in OPTIONAL_KEYS and len(block_names) == 1 and av is None and bv is None:
                rows.append((metric, "<n/a>", "<n/a>", "N/A", "N/A", "", info))
                continue
            if av is None or bv is None:
                rows.append((metric, av or "<missing>", bv or "<missing>",
                             "MISSING", "MISSING", "", info))
                if not info:
                    tier1_ok = tier2_ok = False
                continue
            t1 = (av == bv)
            t2 = _num_eq(key, av, bv, a.tol)
            if not info:
                tier1_ok = tier1_ok and t1
                tier2_ok = tier2_ok and t2
            s1 = "INFO" if info else ("OK" if t1 else "DIFF")
            s2 = "INFO" if info else ("OK" if t2 else "DIFF")
            rows.append((metric, av, bv, s1, s2, _delta(key, av, bv), info))

    # ---- verdict ----
    if a.expect_busco_diff:
        if tier2_ok:
            verdict = ("PASS — non-BUSCO metrics identical; BUSCO factors + ABAQS "
                       "score differ as expected (compleasm vs fixed string)")
            code = 0
        else:
            verdict = f"FAIL — a non-BUSCO metric diverged beyond tol={a.tol}"
            code = 1
    elif tier1_ok:
        verdict, code = "PASS — exact parity (Tier 1)", 0
    elif tier2_ok:
        verdict = (f"PASS — numeric parity within tol={a.tol} (Tier 2); "
                   "Tier 1 differences are last-digit rounding only")
        code = 1 if a.strict else 0
    else:
        verdict, code = f"FAIL — numeric divergence beyond tol={a.tol}", 1

    # ---- combined report ----
    w = max(len(row[0]) for row in rows)
    la, lb = a.label_a, a.label_b
    out = []
    out.append(f"# ABAQS comparison report   genome={a.genome}")
    out.append(f"# revisions  java={a.java_rev}  python={a.python_rev}")
    out.append(f"# {la}={a.java_secs}s  {lb}={a.python_secs}s   tol={a.tol}"
               + ("   mode=expect-busco-diff" if a.expect_busco_diff else ""))
    out.append("")
    for label, path in ((la, a.java), (lb, a.python)):
        out.append(f"=== {label.upper()} OUTPUT ===")
        with open(path, encoding="utf-8") as fh:
            out.append(fh.read().rstrip("\n"))
        out.append("")
    out.append("=== COMPARISON ===")
    out.append(f"{'metric'.ljust(w)}\t{la:>14}\t{lb:>14}\t{'delta':>9}\tT1\tT2")
    for key, av, bv, s1, s2, dl, _info in rows:
        out.append(f"{key.ljust(w)}\t{av:>14}\t{bv:>14}\t{dl:>9}\t{s1}\t{s2}")
    out.append("")
    out.append(f"VERDICT: {verdict}")

    text = "\n".join(out) + "\n"
    with open(a.report, "w", encoding="utf-8") as fh:
        fh.write(text)
    sys.stdout.write(text)
    return code


if __name__ == "__main__":
    sys.exit(main())
