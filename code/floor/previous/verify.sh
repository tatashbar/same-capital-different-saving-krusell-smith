#!/bin/sh
set -eu
cd "$(dirname "$0")/prior/evidence"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
compare () {
  echo "Checking $PWD / $1"
  python3 "$1" > replay.tmp
  cmp replay.tmp "$2"
  rm replay.tmp
}
(cd mid_lead && compare groups.py groups.txt && compare final.py final.txt && compare proof.py checked.txt)
(cd mid_map && compare screen.py screen.txt && compare history.py history.txt && compare tilt.py tilt.txt && compare table.py table.txt && compare combined.py map.csv)
(cd mid_audit && compare check.py checked.txt)
(cd mid_formula && compare verify.py checked.txt && compare obstruction.py obstruction.txt)
(cd mid_bridge && python3 floor.py && sha256sum -c floor.sha && compare report.py checked.txt)
(cd mid_mean && sh run.sh > replay1 && cmp replay1 checked.txt)
(cd mid_mean/alt && sh run.sh > replay1 && cmp replay1 checked.txt)
(cd mid_bridge && compare joint.py joint.txt && compare alt.py alt.txt)
(cd mid_ratio && compare check.py checked.txt && compare mae.py mae.txt)
echo "All new transcripts matched."
