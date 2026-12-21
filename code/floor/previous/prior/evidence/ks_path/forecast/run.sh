#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d "$PWD"/verify.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
cp *.py *.cpp "$work"
cd "$work"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all multi.cpp -o multi
python3 -u forecast.py > checked.txt
cmp forecast.csv ../forecast.csv
cmp checked.txt ../checked.txt
cat checked.txt
