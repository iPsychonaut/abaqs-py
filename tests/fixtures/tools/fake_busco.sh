#!/usr/bin/env bash
# Stand-in for BUSCO, used to test --busco-command-line without BUSCO.
#
# Called as: fake_busco.sh <busco-dir> --mode prot --in FILE --out_path DIR
#                          --out NAME --force
# <busco-dir> comes from the $[working-dir] substitution. Since upstream
# commit cbfe3c3 the tool is started inside that folder, FILE is an absolute
# path and DIR is the folder itself.
#
# Writes DIR/<NAME>/short_summary.specific.synth_odb10.<NAME>.txt (a copy of
# the fixture summary), <busco-dir>/args.txt (the arguments it got, with the
# busco folder replaced by <busco>) and <busco-dir>/started-in.txt (whether
# it was started inside <busco-dir>). As in BUSCO 5, a relative DIR is read
# from the folder the tool was started in, and without --out_path the
# result goes to that folder.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
started="$(pwd -P)"
cd "$1"
shift
if [ "$started" = "$(pwd -P)" ]; then echo "busco folder" > started-in.txt; else echo "other folder" > started-in.txt; fi
recorded=()
for arg in "$@"; do recorded+=("${arg/#$PWD/<busco>}"); done
printf '%s\n' "${recorded[*]}" > args.txt
input=""; output=""; out_path="$started"
while [ $# -gt 0 ]; do
  case "$1" in
    --in) input="$2"; shift 2 ;;
    --out) output="$2"; shift 2 ;;
    --out_path) out_path="$2"; shift 2 ;;
    *) shift ;;
  esac
done
[ -s "$input" ] || { echo "fake_busco: input not found: $input" >&2; exit 3; }
case "$out_path" in /*) ;; *) out_path="$started/$out_path" ;; esac
mkdir -p "$out_path/$output"
cp "$here/../data/short_summary.specific.synth_odb10.synth1.txt" \
   "$out_path/$output/short_summary.specific.synth_odb10.$output.txt"
