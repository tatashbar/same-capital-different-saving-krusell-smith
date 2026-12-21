#!/bin/sh
set -eu
cd "$(dirname "$0")"
build=$(mktemp -d "$PWD"/check.XXXXXXXX)
trap 'rm -rf "$build"' EXIT
cp bands.py restrict.py verify.py lower.cpp savings.py coefs.txt potential.txt common.py proof.py check.py check.cpp free.py freecoef Vbad extra.py t330 t310 t300 t290 t285 "$build"
cd "$build"
export PYTHONDONTWRITEBYTECODE=1
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all lower.cpp -o lower
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all check.cpp -o check
python3 -u free.py
python3 -u bands.py
python3 -u verify.py
python3 -u extra.py
python3 -u proof.py
