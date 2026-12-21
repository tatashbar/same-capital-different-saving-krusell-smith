#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d "$PWD"/order.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
cp common.py free.py freecoef lower.cpp "$work"
cd "$work"
export PYTHONDONTWRITEBYTECODE=1
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all lower.cpp -o lower
python3 free.py >out
diff -u ../checked.txt out
cat out
