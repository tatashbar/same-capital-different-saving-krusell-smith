#!/bin/sh
set -eu
if [ "$#" != 3 ]; then echo "Usage: sh run.sh path-to-witness-directory low|middle|high 320|328"; exit 1; fi
src=$(cd "$1" && pwd)
cd "$(dirname "$0")"
tmp=$(mktemp -d "$PWD"/check.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
cp audit.py slopes.cc "$tmp/"
cd "$tmp"
unset PYTHONOPTIMIZE
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all slopes.cc -o slopes
python3 -u audit.py "$src" "$2" "$3"
