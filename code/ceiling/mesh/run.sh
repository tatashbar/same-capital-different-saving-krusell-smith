#!/bin/sh
set -eu
test "$#" -eq 2 || { echo "usage: sh run.sh /path/to/KS_Dynamics /path/to/cash.dat" >&2; exit 1; }
old="$(realpath "$1")"
cash="$(realpath "$2")"
cert="$old/prior"
cd "$(dirname "$0")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
export LC_ALL=C
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
unset PYTHONOPTIMIZE
cp cdf2.py inputs2.py "$cert/extension/conditioned.py" "$cert/lower/improved.csv" "$work"
cp post.py grid.py potential.txt data.sha256 "$work"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$cert/euler/tangent.cpp" -o "$work/tangent"
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all "$cert/extension/conditional.cpp" -o "$work/conditional"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all combo.cpp -o "$work/combo"
g++ -O3 -std=c++17 -DDEN=20 -fsanitize=undefined -fno-sanitize-recover=all combo.cpp -o "$work/fine"
(cd "$work"
 python3 cdf2.py 4 >cdf4
 python3 inputs2.py "$cash" 4 >bd4
 sha256sum -c data.sha256
 python3 grid.py >grid.dat
 cp cdf4 cdf2.tmp
 cat potential.txt bd4 >full4
 jobs=""
 for k in 0 1 2 3; do
    ./combo $((1811+176*k)) $((1987+176*k)) block <full4 >"out4.$k" &
    jobs="$jobs $!"
 done
 for j in $jobs; do wait "$j"; done
 cat out4.? >mesh.txt
 jobs=""
 for k in 0 1 2 3; do
    ./fine $((1811+73*k)) $((1884+73*k)) block <full4 >"out20.$k" &
    jobs="$jobs $!"
 done
 for j in $jobs; do wait "$j"; done
 cat out20.? >fine.txt
 python3 post.py
) > "$work/report"
cmp "$work/upper.txt" upper.txt
diff -u checked.txt "$work/report"
cat "$work/report"
