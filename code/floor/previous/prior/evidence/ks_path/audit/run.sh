#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
dir=$(mktemp -d "$PWD/test.XXXXXXXX")
trap 'rm -rf "$dir"' EXIT
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all audit.cpp -o "$dir/audit"
for caseid in main gap wide; do
 python3 prices.py "$caseid" >"$dir/prices"
 table="../st_$caseid/out0"
 if [ ! -f "$table" ]; then
    src="../$caseid"
    if [ "$caseid" = main ]; then src=../run; fi
    mkdir "$dir/$caseid"
    cp "$src/"*.py "$src/lower.cpp" "$dir/$caseid"
    (cd "$dir/$caseid" && g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all -fopenmp lower.cpp -o lower && python3 -c 'from bands import make;make(0)' >make.log)
    table="$dir/$caseid/out0"
 fi
 "$dir/audit" "$caseid" "$table" <"$dir/prices" >>"$dir/received"
 if [ "$table" = "$dir/$caseid/out0" ]; then rm "$table"; fi
done
cat "$dir/received"
cmp "$dir/received" checked.txt
