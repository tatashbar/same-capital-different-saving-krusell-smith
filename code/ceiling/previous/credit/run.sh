#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
export OPENBLAS_NUM_THREADS=1
lower=$(realpath "$1")
if [ -n "${3:-}" ]; then export_gain=$(realpath -m "$3"); fi
[ -z "${2:-}" ] || cash=$(realpath "$2")
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp "$lower"/common.py "$lower"/cash.py "$lower"/tangent.cpp "$lower"/conditional.cpp "$lower"/conditioned.py "$lower"/improved.csv "$tmp"/
cp glue.py gain.cpp tilt.py combine.py tails.py cashbound.py "$tmp"/
if [ -z "${cash:-}" ]; then
  cp "$lower"/floor.cpp "$tmp"/
  (cd "$tmp" && python3 cash.py >/dev/null)
else
  cp "$cash" "$tmp"/cash.dat
fi
(
 cd "$tmp"
 for name in tangent conditional gain; do
   g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -o "$name"
 done
 python3 tails.py
 python3 glue.py >input.dat
 ./gain <input.dat >gain.dat
 python3 combine.py
 python3 tilt.py
 python3 cashbound.py
) > "$tmp/log"
cmp "$tmp/credit.csv" credit.csv
cmp "$tmp/tilt.csv" tilt.csv
cmp "$tmp/cashbound.txt" cashbound.txt
diff -u checked.txt "$tmp/log"
cat "$tmp/log"
if [ -n "${export_gain:-}" ]; then cp "$tmp/gain.dat" "$export_gain"; fi
