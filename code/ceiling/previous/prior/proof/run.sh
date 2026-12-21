#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
python3 shape.py
python3 inputs.py > "$tmp/in"
g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all certify.cpp -o "$tmp/check"
"$tmp/check" < "$tmp/in" > "$tmp/log"
diff -u checked.txt "$tmp/log"
cat "$tmp/log"
python3 summary.py
