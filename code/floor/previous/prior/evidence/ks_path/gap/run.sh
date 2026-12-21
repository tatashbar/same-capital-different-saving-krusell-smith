#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
work=$(mktemp -d "$PWD"/check.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
cp *.py lower.cpp "$work"
cd "$work"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all lower.cpp -o lower
python3 -c 'from bands import make;make(0)'
python3 terminal.py >log
cat log
cmp log ../verified.txt
