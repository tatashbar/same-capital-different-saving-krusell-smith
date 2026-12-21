#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
base=$PWD
work=$(mktemp -d "$PWD"/verify.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
check_output() {
  (cd "$1"; python3 "$2.py" >"$work/output"; cmp "$work/output" "$3.txt")
  echo "Passed $1/$2.py"
}
check_output history certify checked
check_output history paired paired
check_output pool independent independent
check_output pool pool verified
check_output poly model checked
check_output forecast affine affine
check_output forecast mean mean
check_output prior/cycles check checked
check_output prior/width widths checked
check_output prior/top proof cert
for dir in price tails forecast order endpoint run gap wide audit; do
 echo "Checking $dir"
 sh "$dir/run.sh" >"$work/$dir.txt"
 if [ "$dir" = tails ]; then sh tails/extra.sh >"$work/extra"; fi
done
echo 'New calculations passed.'
