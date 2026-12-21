#!/usr/bin/env bash
#
# Differential parity run: execute the upstream Java ABAQS (pinned commit, see
# setup_env.sh) and the Python port on the EXACT same inputs, then compare
#   * both blocks of the result table (before and after filtering),
#   * bins.tsv and computations.tsv written with -vo (within 1e-9),
#   * the sets of TE mRNA ids, incomplete mRNA ids and isoform groups (-v logs),
#   * the set of retained mRNA ids in the filtered annotation (-og).
#
# Prereq: run setup_env.sh once, then `conda activate abaqs`.
#
# Optional environment:
#   BUSCO_SUMMARY   BUSCO short_summary*.txt handed to both tools with -ibf
#                   (default: the fixed BUSCO_STRING with -ib)
#   GFF3_ID_MAPPER  -mg value. Default reads the JGI proteinId attribute, which
#                   is what the JGI IPR table uses. Set it empty for the
#                   upstream default (the mRNA ID).
#   EXTRA_ARGS      further options for both tools, e.g. "-sdc NaN"
#
# Put the downloaded JGI files in $RAW_DIR (or point RAW_DIR at them), e.g.:
#   RAW_DIR=/mnt/c/Users/theda/Downloads bash run_parity.sh
#
set -euo pipefail

# ---------- Configuration (override via env) ----------
ABAQS_JAVA_DIR="${ABAQS_JAVA_DIR:-/mnt/c/Users/theda/Desktop/abaqs-java}"
JAR="${JAR:-$ABAQS_JAVA_DIR/target/abaqs-jar-with-dependencies.jar}"
PY_ABAQS="${PY_ABAQS:-abaqs}"                 # console script from `pip install -e`
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMPARE="${COMPARE:-$SCRIPT_DIR/compare_abaqs.py}"

RAW_DIR="${RAW_DIR:-$HOME/abaqs-parity/raw}"   # where the downloaded JGI files live
OUT_DIR="${OUT_DIR:-$HOME/abaqs-parity/out}"   # where results are written
GENOME="${GENOME:-Altalt1}"
TOL="${TOL:-0.0001}"                           # Tier-2 tolerance = 1 unit of last displayed digit
JGI_GFF3_ID_MAPPER='attributes:proteinId:.*->{0}'
GFF3_ID_MAPPER="${GFF3_ID_MAPPER-$JGI_GFF3_ID_MAPPER}"
BUSCO_SUMMARY="${BUSCO_SUMMARY:-}"
EXTRA_ARGS="${EXTRA_ARGS:-}"

# Fixed BUSCO string handed IDENTICALLY to both tools (parity, not biology).
BUSCO_STRING="${BUSCO_STRING:-C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758}"

mkdir -p "$OUT_DIR"
[[ -f "$JAR" ]] || { echo "ERROR: jar not found: $JAR  (run setup_env.sh)" >&2; exit 2; }

# ---------- Resolve inputs ----------
# Find the first file matching a (case-insensitive) glob anywhere under RAW_DIR.
# Recursive so it works whether the Globus download is flat or keeps its nested
# Altalt1/Mycocosm/Annotation/... directory layout.
find_one() {
  [[ -d "$RAW_DIR" ]] || return 0
  find "$RAW_DIR" -type f -iname "$1" | sort | sed -n '1p'
}

# GFF3: prefer the clean, FILTERED GeneCatalog .gff3.gz (both tools read .gz
# directly). Fall back to an extracted/tarballed all-models GFF3 if that's all
# that's present. NB: never the *.gff.gz, which is the old GFF2 format.
GFF3="${GFF3:-}"
if [[ -z "$GFF3" ]]; then
  GFF3="$(find_one "${GENOME}_GeneCatalog_*.gff3.gz")"
  [[ -z "$GFF3" ]] && GFF3="$(find_one "${GENOME}_GeneCatalog_*.gff3")"
  if [[ -z "$GFF3" ]]; then
    tgz="$(find_one "${GENOME}_all_genes_*.gff3.tgz")"
    if [[ -n "$tgz" ]]; then
      echo "==> Extracting GFF3 from tarball..."
      tar -xzf "$tgz" -C "$RAW_DIR"
      GFF3="$(find "$RAW_DIR" -type f -iname '*.gff3' | sort | head -n1)"
    fi
  fi
fi
[[ -n "$GFF3" && -f "$GFF3" ]] || { echo "ERROR: GFF3 not found under $RAW_DIR" >&2; exit 3; }

# Soft-masked assembly so the CDS-masking / TE code paths are exercised.
SCAFFOLDS="${SCAFFOLDS:-$(find_one "${GENOME}_AssemblyScaffolds_Repeatmasked.fasta.gz")}"
[[ -z "$SCAFFOLDS" ]] && SCAFFOLDS="$(find_one "${GENOME}_AssemblyScaffolds.fasta.gz")"
[[ -n "$SCAFFOLDS" && -f "$SCAFFOLDS" ]] || { echo "ERROR: scaffolds not found under $RAW_DIR" >&2; exit 3; }

# Domains (IPR/Pfam): prefer the GeneCatalog table so its protein IDs match the
# GeneCatalog GFF3 above.
# Set DOMAINS to an empty string to exercise v1.1.0 without a domain source.
if [[ -z "${DOMAINS+x}" ]]; then
  DOMAINS="$(find_one "${GENOME}_GeneCatalog_*_IPR.tab.gz")"
  [[ -z "$DOMAINS" ]] && DOMAINS="$(find_one "${GENOME}_*_IPR.tab.gz")"
fi

# Shared argument list, identical for both tools.
COMMON_ARGS=( -ig "$GFF3" -is "$SCAFFOLDS" )
if [[ -n "$BUSCO_SUMMARY" ]]; then
  [[ -f "$BUSCO_SUMMARY" ]] || { echo "ERROR: BUSCO summary not found: $BUSCO_SUMMARY" >&2; exit 3; }
  COMMON_ARGS+=( -ibf "$BUSCO_SUMMARY" )
else
  COMMON_ARGS+=( -ib "$BUSCO_STRING" )
fi
[[ -n "$GFF3_ID_MAPPER" ]] && COMMON_ARGS+=( -mg "$GFF3_ID_MAPPER" )
if [[ -n "$EXTRA_ARGS" ]]; then
  read -r -a extra_args <<< "$EXTRA_ARGS"
  COMMON_ARGS+=( "${extra_args[@]}" )
fi
if [[ -n "$DOMAINS" ]]; then
  COMMON_ARGS+=( -id "$DOMAINS" )
else
  echo "No domain file found. Using the v1.1.0 no-domain rule." >&2
fi

echo "==> Inputs:"
printf '    %s\n' "GFF3:      $GFF3" "SCAFFOLDS: $SCAFFOLDS" "DOMAINS:   ${DOMAINS:-<none>}" \
  "BUSCO:     ${BUSCO_SUMMARY:-$BUSCO_STRING}" "-mg:       ${GFF3_ID_MAPPER:-<upstream default>}" "EXTRA:     ${EXTRA_ARGS:-<none>}"

JAVA_OUT="$OUT_DIR/${GENOME}_java.tsv"
PY_OUT="$OUT_DIR/${GENOME}_python.tsv"
REPORT="$OUT_DIR/${GENOME}_parity_report.tsv"
JAVA_VO="$OUT_DIR/${GENOME}_java_vo";   PY_VO="$OUT_DIR/${GENOME}_python_vo"
JAVA_LOG="$OUT_DIR/${GENOME}_java.log"; PY_LOG="$OUT_DIR/${GENOME}_python.log"
JAVA_OG="$OUT_DIR/${GENOME}_java_filtered.gff3"
PY_OG="$OUT_DIR/${GENOME}_python_filtered.gff3"
rm -rf "$JAVA_VO" "$PY_VO"; mkdir -p "$JAVA_VO" "$PY_VO"

# ---------- Run JAVA ----------
# Both programs send verbose logs to stdout.
echo "==> Running Java..."
j_start=$(python3 -c 'import time; print(time.time())')
java -jar "$JAR" "${COMMON_ARGS[@]}" -v -vo "$JAVA_VO" -og "$JAVA_OG" -o "$JAVA_OUT" > "$JAVA_LOG"
j_end=$(python3 -c 'import time; print(time.time())')
J_SECS=$(awk "BEGIN{printf \"%.2f\", $j_end-$j_start}")

# ---------- Run PYTHON (same inputs, same arguments) ----------
echo "==> Running Python..."
p_start=$(python3 -c 'import time; print(time.time())')
$PY_ABAQS "${COMMON_ARGS[@]}" -v -vo "$PY_VO" -og "$PY_OG" -o "$PY_OUT" > "$PY_LOG"
p_end=$(python3 -c 'import time; print(time.time())')
P_SECS=$(awk "BEGIN{printf \"%.2f\", $p_end-$p_start}")

echo "==> Runtime: Java ${J_SECS}s   Python ${P_SECS}s"

# ---------- Compare: writes the combined report and sets the exit code ----------
status=0
python3 "$COMPARE" \
  --genome "$GENOME" \
  --java "$JAVA_OUT" --python "$PY_OUT" \
  --java-vo "$JAVA_VO" --python-vo "$PY_VO" \
  --java-log "$JAVA_LOG" --python-log "$PY_LOG" \
  --java-og "$JAVA_OG" --python-og "$PY_OG" \
  --java-secs "$J_SECS" --python-secs "$P_SECS" \
  --strict --tol "$TOL" \
  --report "$REPORT" || status=$?

echo
echo "==> Combined report written to: $REPORT"
exit $status
