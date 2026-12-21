#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d "$PWD"/endpoint.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
cp scalar.py common.py pv.py savings.py verify.py bands.py coefs.txt lower.cpp "$work"
cd "$work"
export PYTHONDONTWRITEBYTECODE=1
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all lower.cpp -o lower
{
 python3 scalar.py
 python3 pv.py
 python3 bands.py
 python3 verify.py
} >out
diff -u ../checked.txt out
cat out
