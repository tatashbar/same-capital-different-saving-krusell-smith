#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
cd evidence
sh ../pre.sh
(cd wh_lead && python3 close.py)
(cd ix_moments && python3 gen.py)
for tag in 768 765; do
 (cd wh_upper && python3 verify.py "$tag" > "replay$tag.log" && diff -u "checked$tag.txt" "replay$tag.log")
done
(cd wh_moments && python3 verify.py > replay.log && diff -u checked.txt replay.log)
echo 'New certificates passed.'
