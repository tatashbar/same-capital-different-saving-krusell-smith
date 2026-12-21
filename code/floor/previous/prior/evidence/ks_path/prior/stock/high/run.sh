#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d "$PWD"/rerun.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
cp *.py *.cpp coefs.txt "$work"
cd "$work"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all lower.cpp -o lower
python3 bands.py
python3 verify.py >checked.txt
cmp checked.txt ../checked.txt
cat checked.txt
