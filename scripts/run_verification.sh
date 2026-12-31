#!/usr/bin/env bash
# Verification runs, the domain-size study and the field on the title page. Output: data/rerun/
set -e
cd "$(dirname "$0")/.."
out=data/rerun; mkdir -p $out
bin/dsmc 2 3 0.02 0.1 1 0 1 0 0.004 40 0.16 5 $out/reflected_shock     # Mach 3 gas stopped by a wall
bin/dsmc 3 1 0.05 1 1 0 1 0 0.05 200 0.6 5 $out/equilibrium_box        # relaxation to one temperature
bin/dsmc 0 6 0.2 0.45 1.6 0.7 0.2 1 0.02 14 2.5 5 $out/cover           # title page
cmp $out/equilibrium_box.hist data/verification/equilibrium_box.hist && echo "equilibrium box: identical to the stored run"
python3 scripts/run_cases.py --cases cases/domain_study.csv --all --out $out/domain_study --jobs "${1:-2}"
