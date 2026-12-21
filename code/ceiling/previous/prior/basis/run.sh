#!/bin/sh
set -eu
cd "$(dirname "$0")"
base=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
# The earlier archive is shipped unpacked as code/floor/previous (identical files); it is copied from there.
mkdir -p "$tmp/ks_middle" && cp -R "$base/../../../../floor/previous/." "$tmp/ks_middle/"
cd "$tmp/ks_middle/prior/evidence"
cmp ks_path/forecast/forecast.csv "$base/../lower/forecast.csv"
(cd ix_households && python3 verify.py > "$tmp/order" 2>&1 && diff -u checked.txt "$tmp/order")
cat "$tmp/order"
(cd wh_paired && python3 transfer_poly.py > "$tmp/trans" 2>&1 && diff -u transfer.txt "$tmp/trans")
cat "$tmp/trans"
