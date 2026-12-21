#!/bin/sh
set -eu
cd "$(dirname "$0")"
base=$PWD
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for d in poor euler barrier; do cmp lower/forecast.csv "$d/forecast.csv"; done
cmp lower/improved.csv barrier/improved.csv
head -n 716 lower/improved.csv > "$tmp/used.csv"
cmp "$tmp/used.csv" poor/improved.csv
cmp euler/weighted.txt barrier/weighted.txt
cmp extension/inherited.txt barrier/inherited.txt
cmp euler/drift.txt barrier/drift.txt
echo 'All copies of shared tables agree.'
(
set -e
sh lower/run.sh "$tmp/cash.dat" > "$tmp/lower"
sh euler/run.sh "$tmp/cash.dat" > "$tmp/euler"
sh extension/run.sh "$base/euler" "$tmp/cash.dat" > "$tmp/extension"
sh proof/run.sh > "$tmp/proof"
) &
a=$!
(
set -e
sh poor/run.sh > "$tmp/poor"
python3 mpc/check.py > "$tmp/mpc"
diff -u mpc/checked.txt "$tmp/mpc"
(cd history && python3 check.py) > "$tmp/history"
diff -u history/checked.txt "$tmp/history"
(cd upper && python3 exact.py) > "$tmp/upper"
diff -u upper/output.txt "$tmp/upper"
sh barrier/run.sh > "$tmp/barrier"
sh basis/run.sh > "$tmp/basis"
) &
b=$!
err=0
wait "$a" || err=1
wait "$b" || err=1
for d in basis lower euler extension proof mpc poor history upper barrier
do
   echo "=== $d ==="
   cat "$tmp/$d" || err=1
done
test "$err" = 0
echo 'All new certificate outputs match.'
