#!/usr/bin/env bash
#
# Phase 6 measurements for one genome:
#   1. wall time, peak memory and determinism of Java and abaqs-py
#      (phase6_metrics.py: 10 runs per program, median of runs 2 to 6);
#   2. the effect of every correction flag of abaqs-py on the classification
#      of the gene models and on the agreement with the published tables
#      (fix_flag_effects.py).
#
# Required environment:
#   GENOME, GFF3, SCAFFOLDS, DOMAINS   as for run_parity.sh
#   BUSCO_SUMMARY                      BUSCO short_summary*.txt of the genome
#   ABAQS_JAVA_DIR or JAR              the upstream build
#
# Optional environment:
#   PY_ABAQS        command that starts abaqs-py (default: abaqs)
#   OUT_ROOT        results go to $OUT_ROOT/$GENOME (default: $HOME/abaqs-parity/phase6)
#   GFF3_ID_MAPPER  -mg value (default: the JGI proteinId attribute; empty for the upstream default)
#   RUNS            runs per program (default 10)
#   STEPS           "metrics", "fixes" or "metrics fixes" (default: both)
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GENOME="${GENOME:?set GENOME to the portal id}"
GFF3="${GFF3:?set GFF3}"
SCAFFOLDS="${SCAFFOLDS:?set SCAFFOLDS}"
DOMAINS="${DOMAINS:?set DOMAINS}"
BUSCO_SUMMARY="${BUSCO_SUMMARY:?set BUSCO_SUMMARY to the BUSCO short_summary file}"
ABAQS_JAVA_DIR="${ABAQS_JAVA_DIR:-/mnt/c/Users/theda/Desktop/abaqs-java}"
JAR="${JAR:-$ABAQS_JAVA_DIR/target/abaqs-jar-with-dependencies.jar}"
PY_ABAQS="${PY_ABAQS:-abaqs}"
OUT_ROOT="${OUT_ROOT:-$HOME/abaqs-parity/phase6}"
JGI_GFF3_ID_MAPPER='attributes:proteinId:.*->{0}'
GFF3_ID_MAPPER="${GFF3_ID_MAPPER-$JGI_GFF3_ID_MAPPER}"
RUNS="${RUNS:-10}"
STEPS="${STEPS:-metrics fixes}"

for file in "$GFF3" "$SCAFFOLDS" "$DOMAINS" "$BUSCO_SUMMARY"; do
  [[ -f "$file" ]] || { echo "ERROR: file not found: $file" >&2; exit 3; }
done
ROOT="$OUT_ROOT/$GENOME"
mkdir -p "$ROOT"

if [[ " $STEPS " == *" metrics "* ]]; then
  [[ -f "$JAR" ]] || { echo "ERROR: jar not found: $JAR  (run setup_env.sh)" >&2; exit 2; }
  python3 "$SCRIPT_DIR/phase6_metrics.py" --genome "$GENOME" --jar "$JAR" --py-abaqs "$PY_ABAQS" \
    --gff3 "$GFF3" --scaffolds "$SCAFFOLDS" --domains "$DOMAINS" --busco-summary "$BUSCO_SUMMARY" \
    --mg "$GFF3_ID_MAPPER" --runs "$RUNS" --out-dir "$ROOT/metrics" | tee "$ROOT/${GENOME}_metrics.md"
  echo
fi

if [[ " $STEPS " == *" fixes "* ]]; then
  python3 "$SCRIPT_DIR/fix_flag_effects.py" --genome "$GENOME" \
    --gff3 "$GFF3" --scaffolds "$SCAFFOLDS" --domains "$DOMAINS" --busco-summary "$BUSCO_SUMMARY" \
    --mg "$GFF3_ID_MAPPER" --out "$ROOT/${GENOME}_fix_flags.tsv" | tee "$ROOT/${GENOME}_fix_flags.md"
fi
