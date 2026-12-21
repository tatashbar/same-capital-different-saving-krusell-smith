#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
(cd ../prior/proof && python3 shape.py)
python3 calculus.py
python3 generate.py ../final/upper.txt >"$dir/in"
for name in check knots; do
  g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -o "$dir/$name"
done
"$dir/knots" <"$dir/in"
"$dir/check" fitted.txt 1 8 224 <"$dir/in" >"$dir/fitted.out"
"$dir/check" adjusted.txt 0 12 320 <"$dir/in" >"$dir/adjusted.out"
for rule in fitted adjusted; do
  diff -u "$rule.out" "$dir/$rule.out"
  cat "$dir/$rule.out"
done
python3 summary.py
