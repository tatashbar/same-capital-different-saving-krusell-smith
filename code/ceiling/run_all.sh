#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
root=$(pwd)
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
sh previous/run_all.sh
sh previous/prior/lower/run.sh "$dir/cash.dat"
cmp mesh/potential.txt joint/potential.txt
sh mesh/run.sh "$root/previous" "$dir/cash.dat"
sh joint/run.sh "$root/previous" "$dir/cash.dat"
sh fine/run.sh "$root/previous" "$dir/cash.dat" "$root/joint"
sh proof/run.sh
echo 'All forecast certificate checks passed.'
