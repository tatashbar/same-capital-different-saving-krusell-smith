set -eu
export PYTHONDONTWRITEBYTECODE=1
(cd wh_lead; python3 variance.py)
(cd wh_paths; python3 age.py)
(cd wh_adversary; python3 check.py)
(cd wh_households; python3 transfer.py)
(cd wh_paired; python3 verify.py; python3 transfer_poly.py)
