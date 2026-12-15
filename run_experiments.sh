#!/bin/bash

set -e
cd "$(dirname "$0")"

python3 scripts/run_pso.py --config configs/whittier_bounds_franco.json --name fParam_fa10k
python3 scripts/run_nga.py --config configs/whittier_bounds_franco.json --name fParam_fa10k
python3 scripts/run_ga.py --config configs/whittier_bounds_franco.json --name fParam_fa10k

echo "All experiments completed!"