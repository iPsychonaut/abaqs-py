#!/usr/bin/env bash
# Stand-in for BUSCO, used to test --busco-command-line without BUSCO.
#
# Called as: fake_busco.sh <busco-dir> --mode prot --in FILE --out NAME --force
# <busco-dir> comes from the $[working-dir] substitution. Like the docker
# example in the upstream source, the tool works inside that folder.
#
# Writes <busco-dir>/<NAME>/short_summary.specific.synth_odb10.<NAME>.txt (a
# copy of the fixture summary) and <busco-dir>/args.txt (the arguments it got).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$1"
shift
printf '%s\n' "$*" > args.txt
input=""; output=""
while [ $# -gt 0 ]; do
  case "$1" in
    --in) input="$2"; shift 2 ;;
    --out) output="$2"; shift 2 ;;
    *) shift ;;
  esac
done
[ -s "$input" ] || { echo "fake_busco: input not found: $input" >&2; exit 3; }
mkdir -p "$output"
cp "$here/../data/short_summary.specific.synth_odb10.synth1.txt" \
   "$output/short_summary.specific.synth_odb10.$output.txt"
