#!/bin/sh
set -eu
if [ "$#" -ne 2 ]; then echo 'usage: sh run.sh /path/to/KS_Ceiling /path/to/cash.dat' >&2;exit 2; fi
unset PYTHONOPTIMIZE
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
dir=$(realpath "$(dirname "$0")")
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
sh "$dir/prepare.sh" "$1" "$2" "$temp"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all "$dir/loss.cpp" -o "$temp/loss"
"$temp/loss" <"$temp/inputs" >"$temp/out"
python3 "$dir/base.py" >>"$temp/out"
diff -u "$dir/checked.txt" "$temp/out"
cat "$temp/out"
