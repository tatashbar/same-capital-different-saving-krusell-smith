#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cmp ix_adversary/forecast.csv ks_path/forecast/forecast.csv
python3 ix_finite/check.py
python3 ix_limits/check.py
(cd ix_paired && python3 chain.py)
(cd ix_paths && python3 verify.py && python3 combined.py)
(cd ix_adversary && python3 check.py)
(cd ix_households && python3 verify.py)
(cd ix_moments && python3 high.py && python3 certify.py)
(cd ix_upper && python3 gen.py && python3 verify.py --cached)
(cd ix_moments && python3 corrected.py ../ix_upper/cash_800.dat)
(cd ix_upper && python3 verify.py --805)
python3 lower_mean.py
echo 'New checks completed.'
