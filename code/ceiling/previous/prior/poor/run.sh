#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-3}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp *.py *.cpp forecast.csv improved.csv "$tmp"
(
cd "$tmp"
for prog in tangent conditional forward
do
  g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$prog.cpp" -o "$prog"
done
python3 shares.py > shares.txt
)
diff -u shares.txt "$tmp/shares.txt"
cat "$tmp/shares.txt"
