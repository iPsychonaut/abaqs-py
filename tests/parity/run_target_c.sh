#!/usr/bin/env bash
#
# Target C (report only): run one genome through Java and the port in the six
# configurations of Phase 5 and put the components next to the published row.
#
#   reference distribution   march      upstream file of 2026-03-10 (7698d35), given with -ilr
#                            september  upstream file of 2026-09-03 (a1aefd7), the bundled default
#   suspected-TE cutoff      -sdc NaN, -sdc 0.50, -sdc 0.90 (0.90 is the default)
#
# Each configuration is one run of run_parity.sh, so Java and the port are
# also compared with each other in every configuration.
#
# Required environment:
#   GENOME          portal id, as in the published tables (for example Neucr2)
#   BUSCO_SUMMARY   BUSCO short_summary*.txt for this genome
# and the inputs run_parity.sh needs (GFF3, SCAFFOLDS, DOMAINS or RAW_DIR,
# ABAQS_JAVA_DIR or JAR).
#
# Optional environment:
#   OUT_ROOT    results go to $OUT_ROOT/$GENOME (default: $HOME/abaqs-parity/target_c)
#   MARCH_REF   the March reference file (default: the copy in tests/fixtures/data)
#
# Exit code: 0 when all six parity comparisons passed, 1 when one of them
# failed, 2 when the table could not be written. Differences from the
# published row never change the exit code.
#
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GENOME="${GENOME:?set GENOME to the portal id}"
BUSCO_SUMMARY="${BUSCO_SUMMARY:?set BUSCO_SUMMARY to the BUSCO short_summary file}"
OUT_ROOT="${OUT_ROOT:-$HOME/abaqs-parity/target_c}"
MARCH_REF="${MARCH_REF:-$SCRIPT_DIR/../fixtures/data/reference-proteins-length-distribution.f1123e3.tsv.gz}"

[[ -f "$BUSCO_SUMMARY" ]] || { echo "ERROR: BUSCO summary not found: $BUSCO_SUMMARY" >&2; exit 2; }
[[ -f "$MARCH_REF" ]] || { echo "ERROR: March reference file not found: $MARCH_REF" >&2; exit 2; }
MARCH_REF="$(cd "$(dirname "$MARCH_REF")" && pwd)/$(basename "$MARCH_REF")"
# run_parity.sh splits EXTRA_ARGS on white space.
[[ "$MARCH_REF" != *[[:space:]]* ]] || { echo "ERROR: the path of the March reference file contains white space: $MARCH_REF" >&2; exit 2; }

ROOT="$OUT_ROOT/$GENOME"
mkdir -p "$ROOT"
export GENOME BUSCO_SUMMARY

failed=0
for reference in march september; do
  for cutoff in NaN 0.50 0.90; do
    name="${reference}_sdc${cutoff}"
    extra="-sdc $cutoff"
    [[ "$reference" == march ]] && extra="$extra -ilr $MARCH_REF"
    echo "==> $GENOME $name"
    if OUT_DIR="$ROOT/$name" EXTRA_ARGS="$extra" bash "$SCRIPT_DIR/run_parity.sh" > "$ROOT/$name.log" 2>&1; then
      echo "    Java and Python agree"
    else
      echo "    parity run failed or differed, see $ROOT/$name.log"
      failed=1
    fi
  done
done

echo
python3 "$SCRIPT_DIR/target_c_table.py" --genome "$GENOME" --root "$ROOT" || exit 2
exit $failed
