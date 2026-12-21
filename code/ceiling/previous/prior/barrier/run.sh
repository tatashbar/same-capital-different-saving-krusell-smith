#!/bin/sh
set -eu
cd "$(dirname "$0")"
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cp generate.py verify.cpp forecast.csv improved.csv drift.txt weighted.txt inherited.txt "$scratch/"
(
  cd "$scratch"
  python3 generate.py
  g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all verify.cpp -o barrier
  ./barrier < grid.dat
) > "$scratch/output"
cat "$scratch/output"
diff -u checked.txt "$scratch/output"
