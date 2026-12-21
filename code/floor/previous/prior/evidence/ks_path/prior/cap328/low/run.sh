#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d "$PWD"/verify.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
cp *.py *.cpp t328 potentials "$work"
cd "$work"
for f in check iterate; do
 g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all "$f.cpp" -o "$f"
done
{
 python3 ceiling.py
 python3 -c 'from check import *; need(check(328)==0)'
 python3 build.py
 ./iterate <inputs >saving
 python3 verify.py
} >out
diff -u ../verified.txt out
cat out
