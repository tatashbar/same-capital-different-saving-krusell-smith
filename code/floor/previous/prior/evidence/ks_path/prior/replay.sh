#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
for triple in critical/check:results critical/gap_check:gap_results stock/lower:lower stock/gap3t:gap3t lead/pricecheck:price loss/check:results cycles/check:checked; do
 a=${triple%:*}
 b=${triple#*:}
 echo "Checking $a"
 python3 "$a.py" | diff -u "${a%/*}/$b.txt" -
done
sh household/run.sh | diff -u household/verified.txt -
sh household_audit/run.sh household | diff -u household_audit/results.txt -
sh cap310/run.sh | diff -u cap310/verified.txt -
sh stock/high/run.sh
sh stock/refined/run.sh
echo 'All supplementary checks passed.'
