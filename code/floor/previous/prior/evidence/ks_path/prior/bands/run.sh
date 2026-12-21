#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d "$PWD"/replay.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
cp *.py *.cpp "$work"
cd "$work"
export PYTHONDONTWRITEBYTECODE=1
g++ -std=c++17 -O3 -fopenmp -ftrapv floor.cpp -o floor
g++ -std=c++17 -O3 -ftrapv upper.cpp -o upper
g++ -std=c++17 -O3 -fopenmp -ftrapv limit.cpp -o limit
for mode in base main fine;do
 mkdir "$mode"; cd "$mode";ln -s ../floor;ln -s ../upper
 N=1; if test "$mode" = fine;then N=2;fi;export N
 python3 -u ../execute.py "$mode" >log 2>&1
 if test "$mode" != fine; then
    python3 ../ceiling.py >feedback
    python3 ../spread.py >>feedback
    diff -u "../../$mode/feedback" feedback
 fi
 python3 -u ../report.py >summary
 for f in summary log bands.csv; do diff -u "../../$mode/$f" "$f"; done
 tail -6 summary
 cd ..
done
export N=1
python3 polynomial.py >polynomial.csv
diff -u ../polynomial.csv polynomial.csv
python3 exact_limit.py >certificate
./limit <limit.in >limit.out
python3 limsummary.py >>certificate
diff -u ../certificate certificate
python3 compare.py >comparison
diff -u ../comparison comparison
cat comparison
