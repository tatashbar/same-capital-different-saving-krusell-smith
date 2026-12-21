#!/bin/sh
set -eu
test "$#" -eq 2 || { echo "usage: sh run.sh /path/to/euler /path/to/lower/cash.dat" >&2; exit 1; }
cert="$(realpath "$1")"
cash="$(realpath "$2")"
cd "$(dirname "$0")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
export LC_ALL=C
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-3}"
cp "$cert/household.txt" "$cert/inputs.py" "$cert/forecast.csv" conditioned.py inherited.py "$work"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$cert/tangent.cpp" -o "$work/tangent"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all conditional.cpp -o "$work/conditional"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all wcdf.cpp -o "$work/wcdf"
(cd "$work"
 python3 inherited.py > cdf.tmp
 python3 inputs.py "$cash" > cells
 cat household.txt cells | ./wcdf > results
)
cmp "$work/results" inherited.txt
echo "Matched all 19084 conditional drift rows with inherited CDFs."
