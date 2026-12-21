#!/bin/sh
set -eu
dir=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
base=$(cd "${1:-$dir/..}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
python3 "$dir/generate.py" "$base"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all "$dir/check.cpp" -o check
./check < input.dat > actual.txt
cmp actual.txt "$dir/checked.txt"
cat actual.txt
