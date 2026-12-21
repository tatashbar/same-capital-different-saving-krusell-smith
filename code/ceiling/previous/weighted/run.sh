#!/bin/sh
set -eu
test "$#" -eq 3 || { echo "usage: sh run.sh /path/to/KS_Ceiling /path/to/cash.dat /path/to/cashbound.txt" >&2; exit 1; }
cert="$(realpath "$1")"
cash="$(realpath "$2")"
bonus="$(realpath "$3")"
cd "$(dirname "$0")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
export LC_ALL=C
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
unset PYTHONOPTIMIZE
cp inputs.py "$cert/euler/forecast.csv" "$cert/extension/conditioned.py" "$cert/extension/inherited.py" "$cert/lower/improved.csv" "$work"
cp "$bonus" "$work/cashbound.txt"
cp zpost.py post.py grid.py potential.txt data.sha256 "$work"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$cert/euler/tangent.cpp" -o "$work/tangent"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$cert/extension/conditional.cpp" -o "$work/conditional"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all strict.cpp -o "$work/strict"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all ztest.cpp -o "$work/ztest"
(cd "$work"
 python3 inherited.py > cdf.tmp
 python3 inputs.py "$cash" > bd.txt
 sha256sum -c data.sha256
 python3 grid.py > grid.dat
 { cat potential.txt; head -n 4224 bd.txt; } > verification.in
 ./strict < verification.in > main.txt
 python3 post.py
 ./ztest < verification.in > z.out
 python3 zpost.py
)
cmp "$work/upper.txt" upper.txt
cmp "$work/plain.txt" plain.txt
cmp "$work/zupper.txt" zupper.txt
echo "All transport bounds match."
