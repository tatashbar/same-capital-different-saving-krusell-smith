#!/bin/sh
set -eu
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
base=$(pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sh prior/lower/run.sh "$tmp/cash.dat"
(cd prior/proof && python3 shape.py)
sh credit/run.sh "$base/prior/lower" "$tmp/cash.dat" "$tmp/gain.dat"
sh losses/run.sh "$base/prior/lower" "$tmp/cash.dat" "$base/credit" "$tmp/gain.dat"
python3 losses/zcap.py credit/tilt.csv
sh resets/run.sh "$base/prior" "$tmp/cash.dat"
sh weighted/run.sh "$base/prior" "$tmp/cash.dat" "$base/credit/cashbound.txt"
sh revised/run.sh "$base/prior" "$tmp/cash.dat"
sh final/run.sh "$base/prior" "$tmp/cash.dat"
sh barrier/run.sh
sh revised_barrier/run.sh
sh final_barrier/run.sh
