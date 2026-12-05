#!/usr/bin/env python3
"""Three-way ABAQS comparison in one report:

  A = Java     (fixed BUSCO string)
  B = Python   (fixed BUSCO string)   same inputs as A
  C = Python   (compleasm BUSCO)      same inputs, BUSCO from compleasm

Both blocks of the result table ("before filtering" and "after filtering")
are compared.

Two independent checks:
  PARITY   (A vs B): the port must reproduce Java on every row.
       tier1 = same printed value; tier2 = integers equal, factors within --tol.
  REGRESS  (B vs C): switching the BUSCO source must change only the two
       BUSCO factors and the ABAQS score. Every other row must match; the
       BUSCO-driven rows are reported with deltas and never fail.

Exit 0 if PARITY holds (tier2; tier1 with --strict) and REGRESS holds over the
non-BUSCO rows. Otherwise exit 1.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parity_events as pe  # noqa: E402

BUSCO_INFO_KEYS = {"BUSCO duplicated factor", "BUSCO complete factor", "ABAQS score"}


def _num(key, x):
    return int(x.replace(",", "")) if key in pe.INTEGER_ROWS else float(x)


def _num_eq(key, x, y, tol):
    try:
        nx, ny = _num(key, x), _num(key, y)
    except (ValueError, TypeError, AttributeError):
        return False
    if key in pe.INTEGER_ROWS:
        return nx == ny
    if nx != nx and ny != ny:            # both NaN
        return True
    return abs(nx - ny) <= tol


def _delta(key, x, y):
    try:
        nx, ny = _num(key, x), _num(key, y)
    except (ValueError, TypeError, AttributeError):
        return ""
    return f"{ny - nx:+d}" if key in pe.INTEGER_ROWS else f"{ny - nx:+.4f}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome", default="")
    ap.add_argument("--java", required=True)
    ap.add_argument("--py-busco", required=True)
    ap.add_argument("--py-compleasm", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--tol", type=float, default=1e-4)
    ap.add_argument("--secs-java", default="?")
    ap.add_argument("--secs-py-busco", default="?")
    ap.add_argument("--secs-py-compleasm", default="?")
    ap.add_argument("--strict", action="store_true",
                    help="PARITY requires tier1 (same printed values) for exit 0")
    a = ap.parse_args()

    texts = [Path(p).read_text(encoding="utf-8") for p in (a.java, a.py_busco, a.py_compleasm)]
    A, B, C = (pe.parse_result_blocks(t) for t in texts)

    rows = []
    parity_t1 = parity_t2 = regress_ok = True
    for block in ("before", "after"):
        for key in pe.ALL_ROWS:
            av, bv, cv = A[block].get(key), B[block].get(key), C[block].get(key)
            info = key in BUSCO_INFO_KEYS

            # PARITY: Java (A) vs Python fixed BUSCO (B)
            if av is None or bv is None:
                p_stat, p_t1, p_t2 = "MISSING", False, False
            else:
                p_t1 = av == bv
                p_t2 = _num_eq(key, av, bv, a.tol)
                p_stat = "OK" if p_t1 else ("~tol" if p_t2 else "DIFF")
            parity_t1 = parity_t1 and p_t1
            parity_t2 = parity_t2 and p_t2

            # REGRESS: Python fixed (B) vs Python compleasm (C)
            if bv is None or cv is None:
                r_stat, r_ok = "MISSING", False
            elif info:
                r_stat, r_ok = "INFO", True            # expected to move
            else:
                r_ok = _num_eq(key, bv, cv, a.tol)
                r_stat = "OK" if r_ok else "DIFF"
            if not info:
                regress_ok = regress_ok and r_ok

            rows.append((block, key, av, bv, cv, _delta(key, bv, cv), p_stat, r_stat))

    parity_pass = parity_t1 if a.strict else parity_t2
    overall = parity_pass and regress_ok
    code = 0 if overall else 1

    parity_word = ("identical as printed (tier1)" if parity_t1
                   else (f"within tol={a.tol} (tier2)" if parity_t2 else "FAILED"))
    regress_word = "non-BUSCO rows identical" if regress_ok else "FAILED"

    w = max(len(k) for k in pe.ALL_ROWS)
    out = [f"# ABAQS three-way report   genome={a.genome}   tol={a.tol}",
           f"# runtime  java={a.secs_java}s  py-busco={a.secs_py_busco}s  "
           f"py-compleasm={a.secs_py_compleasm}s",
           ""]
    for title, text in zip(("JAVA (fixed BUSCO)", "PYTHON (fixed BUSCO)", "PYTHON (compleasm)"), texts):
        out.append(f"=== {title} ===")
        out.append(text.rstrip("\n"))
        out.append("")
    out.append("=== COMPARISON ===")
    out.append(f"block \t{'metric'.ljust(w)}\t{'java':>13}\t{'py-busco':>13}\t"
               f"{'py-compleasm':>13}\t{'B vs C':>8}\tPARITY\tREGRESS")
    for block, key, av, bv, cv, dl, p_stat, r_stat in rows:
        out.append(f"{block:6s}\t{key.ljust(w)}\t{str(av):>13}\t{str(bv):>13}\t"
                   f"{str(cv):>13}\t{dl:>8}\t{p_stat}\t{r_stat}")
    out.append("")
    out.append(f"PARITY  (java vs py-busco):      {parity_word}")
    out.append(f"REGRESS (py-busco vs compleasm): {regress_word}")
    out.append("VERDICT: " + ("PASS: port reproduces Java; compleasm changes only BUSCO rows"
                              if overall else "FAIL: see DIFF rows above"))

    text = "\n".join(out) + "\n"
    Path(a.report).write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return code


if __name__ == "__main__":
    sys.exit(main())
