#!/bin/bash

set -e
cd "$(dirname "$0")"

python3 scripts/run_pso.py --config configs/whittier_bounds.json --name 10k_FA
python3 scripts/run_nga.py --config configs/whittier_bounds.json --name 10k_FA
python3 scripts/run_ga.py --config configs/whittier_bounds.json --name 10k_FA

echo "All experiments completed!"