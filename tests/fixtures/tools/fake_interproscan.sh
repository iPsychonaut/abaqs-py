#!/usr/bin/env bash
# Stand-in for InterProScan, used to test --interpro-command-line without
# InterProScan.
#
# Called as: fake_interproscan.sh --applications Pfam --formats TSV
#                                 --input FASTA --outfile TSV
# Writes to TSV the lines of the fixture domains table whose protein id is in
# FASTA, and next to FASTA a file args.txt with the arguments it got (the
# working directory is replaced by <wd>).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
recorded=()
input=""; output=""
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
  recorded+=("${args[$i]/#$PWD/<wd>}")
  case "${args[$i]}" in
    --input) input="${args[$((i + 1))]}" ;;
    --outfile) output="${args[$((i + 1))]}" ;;
  esac
done
[ -s "$input" ] || { echo "fake_interproscan: input not found: $input" >&2; exit 3; }
# Java can pass a logical /var path while bash resolves it to /private/var.
# Normalize from the input path too, rather than recording the host temp path.
interpro_dir="$(dirname "$input")"
for ((i = 0; i < ${#recorded[@]}; i++)); do
  recorded[$i]="${recorded[$i]/#$interpro_dir/<wd>/interpro}"
done
if grep -v '^>' "$input" | grep -q '[*]'; then
  echo "fake_interproscan: stop codon in input" >&2; exit 4
fi
printf '%s\n' "${recorded[*]}" > "$(dirname "$input")/args.txt"
awk 'NR == FNR { if (substr($0, 1, 1) == ">") { split(substr($0, 2), f, " "); ids[f[1]] = 1 } next }
     ($1 in ids)' "$input" "$here/../data/synth1.interpro.tsv" > "$output"
