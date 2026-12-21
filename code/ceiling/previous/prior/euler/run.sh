#!/bin/sh
set -eu
export LC_ALL=C
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-3}"
export PYTHONDONTWRITEBYTECODE=1
test "$#" -eq 1 || { echo "usage: sh run.sh /path/to/lower/cash.dat" >&2; exit 1; }
cash="$(realpath "$1")"
cd "$(dirname "$0")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cp conditioned.py inputs.py forecast.csv household.txt stock.txt mean.py "$work"
g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all tangent.cpp -o "$work/tangent"
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all polygon.cpp -o "$work/polygon"
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all weighted.cpp -o "$work/weighted"
(cd "$work"
 python3 inputs.py "$cash" > cells
 cat household.txt cells | ./polygon > results
 cat household.txt cells | ./weighted > augmented
 python3 mean.py results > summary
)
cmp "$work/results" drift.txt
cmp "$work/augmented" weighted.txt
cmp "$work/summary" checked.txt
cat "$work/summary"
