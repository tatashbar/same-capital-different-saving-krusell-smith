#!/bin/sh
set -eu
cd "$(dirname "$0")"
path=$(mktemp -d "$PWD/test.XXXXXXXX")
trap 'rm -rf "$path"' EXIT
cp *.py *.cpp "$path"
cd "$path"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all multi.cpp -o multi
python3 refine.py >output
cat output
if [ -f ../refined.txt ]; then cmp output ../refined.txt; fi
