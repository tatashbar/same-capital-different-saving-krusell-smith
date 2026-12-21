#!/bin/sh
set -eu
if test -d previous/prior/evidence; then cd previous/prior/evidence; fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-3}
unset PYTHONOPTIMIZE
runcheck() (
 cd "$1"
 echo "$1/$2"
 out=$(mktemp .out.XXXXXX)
 trap 'rm -f "$out"' EXIT
 python3 "$2.py" >"$out"
 diff -u "${3:-$2}.txt" "$out"
)
case "${1:-all}" in
 first|all)
 runcheck now_map bridge
 runcheck now_map cross
 runcheck now_map primary terminal
 runcheck now_map second
 runcheck now_review check checked
 runcheck now_review second
 runcheck now_review short
 runcheck now_review indirect
 runcheck now_free check checked
 ;;
esac
case "${1:-all}" in
 fitted|all)
 runcheck now_groups strength checked
 runcheck now_groups audit
 runcheck now_groups gain
 runcheck now_lead check checked
 runcheck now_lead alt
 runcheck now_loss exact checked
 runcheck now_loss harmonic
 runcheck now_groups covering
 (cd now_loss
  tmp=$(mktemp -d .replay.XXXXXX)
  trap 'rm -rf "$tmp"' EXIT
  g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all bellman.cpp -o "$tmp/bellman"
  "$tmp/bellman" >"$tmp/result"
  diff -u bellman.txt "$tmp/result")
 ;;
esac
case "${1:-all}" in
 upper|all)
 runcheck now_ceiling hinge checked
 runcheck now_ceiling second
 runcheck now_lead offset
 runcheck now_lead offset2
 runcheck now_lead clip
 runcheck now_lead clip2
 ;;
esac
echo 'Requested checks passed.'
