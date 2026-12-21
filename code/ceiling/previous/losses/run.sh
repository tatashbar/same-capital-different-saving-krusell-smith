#!/bin/sh
set -eu
test "$#" -eq 4 || { echo 'Usage: sh run.sh /path/to/lower /path/to/cash.dat /path/to/cross /path/to/gain.dat' >&2; exit 1; }
base=$(realpath "$1")
cash=$(realpath "$2")
cross=$(realpath "$3")
gain=$(realpath "$4")
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
unset PYTHONOPTIMIZE
for f in cash.py common.py band.py conditional.cpp tangent.cpp conditioned.py improved.csv; do cp "$base/$f" "$tmp"; done
cp "$cash" "$tmp/cash.dat"
cp loss.cpp setup.py gain_profile.py gain_loss.cpp "$cross/tilt.py" "$tmp"
cp "$gain" "$tmp/gain.dat"
(
cd "$tmp"
for p in tangent conditional loss gain_loss; do
    g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$p.cpp" -o "$p"
done
python3 setup.py
python3 gain_profile.py
./loss > loss.txt
./gain_loss > gain_loss.txt
)
cmp loss.txt "$tmp/loss.txt"
cmp gain_loss.txt "$tmp/gain_loss.txt"
echo 'Matched 28160 static and 28160 forecast-dependent lower bounds for the loss from job risk.'
