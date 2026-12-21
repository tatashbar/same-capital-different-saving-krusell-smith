#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 cycles/check.py | diff -u cycles/checked.txt -
python3 cycles/highgap.py
(cd top && python3 proof.py | diff -u cert.txt -)
(cd sharp && python3 certify.py | diff -u cert.txt -)
for d in low320 upper320 cap328/low cap328/middle cap328/high; do
 echo "Checking $d"
 sh "$d/run.sh" | diff -u "$d/verified.txt" -
done
echo "Endpoint and terminal computations passed."
