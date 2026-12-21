#!/bin/sh
set -eu
cd "$(dirname "$0")"
scratch=$(mktemp -d "$PWD"/verify.XXXXXXXX)
trap 'rm -rf "$scratch"' EXIT
cp cap300.py V300 check.cpp check.py proof.py common.py Vbad t290 t300 t310 t330 "$scratch"
cd "$scratch"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all check.cpp -o check
python3 -u proof.py
python3 -u cap300.py
