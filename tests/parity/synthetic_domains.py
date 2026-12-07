#!/usr/bin/env python3
"""Write a synthetic InterProScan-style domains table for a GFF3 annotation.

For differential runs on public genomes that come without a domains table.
Every mRNA id of the annotation gets a reproducible pseudo-random set of Pfam
domains: none, ordinary domains, a TE domain, suspected TE domains only, or
suspected TE domains with an ordinary one. The assignments have no biological
meaning; they only make both programs take every branch of the TE rule.

Usage:
    python3 tests/parity/synthetic_domains.py IN.gff3[.gz] OUT.tsv [--seed 1]
"""
from __future__ import annotations

import argparse
import gzip
import random
import re
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "abaqs" / "data"
ORDINARY = ("PF00069", "PF00005", "PF07690", "PF00400", "PF00271", "PF00172", "PF04082", "PF00096")


def pfam_list(name: str) -> list:
    text = (DATA / name).read_text(encoding="utf-8")
    return sorted(set(re.findall(r'"(PF\d+)"', text)))


def mrna_ids(path: str):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 9 and parts[2] == "mRNA":
                match = re.search(r"(?:^|;)ID=([^;]+)", parts[8])
                if match:
                    yield match.group(1)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("gff3")
    parser.add_argument("out")
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args(argv)

    te = pfam_list("transposable-elements-pfams.txt")
    suspected = [p for p in pfam_list("suspected-transposable-elements-pfams.txt") if p not in te]
    rng = random.Random(args.seed)
    rows = 0
    with open(args.out, "w", encoding="utf-8") as out:
        for mrna in mrna_ids(args.gff3):
            draw = rng.random()
            if draw < 0.25:
                domains = []
            elif draw < 0.90:
                domains = rng.sample(ORDINARY, rng.randint(1, 3))
            elif draw < 0.93:
                domains = [rng.choice(te)] + rng.sample(ORDINARY, rng.randint(0, 1))
            elif draw < 0.97:
                domains = rng.sample(suspected, rng.randint(1, 2))
            else:
                domains = [rng.choice(suspected), rng.choice(ORDINARY)]
            for domain in domains:
                out.write(f"{mrna}\t0123456789abcdef0123456789abcdef\t250\tPfam\t{domain}\t"
                          f"synthetic domain {domain}\t5\t60\t1.2E-20\tT\t05-12-2026\tIPR000001\tsynthetic entry\n")
                rows += 1
    print(f"{rows} rows written to {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
