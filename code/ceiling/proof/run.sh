#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cmp ../mesh/potential.txt ../joint/potential.txt
python3 generate.py ../mesh/upper.txt ../fine/upper.txt >"$tmp/input"
for file in check knots; do
    g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$file.cpp" -o "$tmp/$file"
done
(
 python3 harmonic.py
 python3 calculus.py
 "$tmp/knots" <"$tmp/input"
) > "$tmp/comparisons.txt"
diff -u comparisons.txt "$tmp/comparisons.txt"
cat "$tmp/comparisons.txt"
"$tmp/check" adjusted.txt 0 12 1400 <"$tmp/input" >"$tmp/adjusted.out"
diff -u adjusted.out "$tmp/adjusted.out"
cat "$tmp/adjusted.out"
python3 summary.py
