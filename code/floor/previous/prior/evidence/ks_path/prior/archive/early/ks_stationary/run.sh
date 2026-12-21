#!/bin/sh
set -eu
cd "$(dirname "$0")"
build=$(mktemp -d ./ks-check.XXXXXXXX)
trap 'rm -rf "$build"' EXIT
cp common.py bands.py savings.py pv.py verify.py lower.cpp potential.txt coefs.txt "$build"
cd "$build"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all lower.cpp -o lower
python3 -u pv.py
python3 -u bands.py
python3 -u verify.py
