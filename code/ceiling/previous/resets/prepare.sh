#!/bin/sh
set -eu
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export PYTHONDONTWRITEBYTECODE=1
base=$(realpath "$1")
cash=$(realpath "$2")
dir=$(realpath "$(dirname "$0")")
mkdir -p "$3"
cd "$3"
cp "$base/extension/conditioned.py" "$base/lower/forecast.csv" .
for p in euler/tangent extension/conditional; do
  g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$base/$p.cpp" -o "${p#*/}"
done
cp "$dir/tables.py" .
python3 tables.py "$cash" "$base/mpc/checked.txt" > inputs
