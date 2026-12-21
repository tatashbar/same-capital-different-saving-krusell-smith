#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
for n in low320 high320 low328 middle328 high328;do
 code=${n%???}
 cap=${n#"$code"}
 src=cap328/$code
 if [ "$n" = low320 ]; then src=low320; fi
 if [ "$n" = high320 ]; then src=upper320; fi
 echo "Checking policy surface $n"
 sh audit320/run.sh "$src" "$code" "$cap" |diff -u "audit320/$n.txt" -
done
echo 'All five alternate policy-surface tests passed.'
