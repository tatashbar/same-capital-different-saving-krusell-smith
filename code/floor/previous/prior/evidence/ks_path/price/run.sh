#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d "$PWD"/price.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
cp *.cpp *.py "$tmp"
cd "$tmp"
unset PYTHONOPTIMIZE
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all trail.cpp -o trail
python3 -u endpoint.py > out
cat out
cmp out ../verified.txt
