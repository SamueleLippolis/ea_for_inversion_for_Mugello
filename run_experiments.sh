#!/bin/bash

set -e
cd "$(dirname "$0")"

python3 scripts/run_pso.py --config configs/whittier_bounds_updatedV1.json --name updatedV1_fa10k_pop36
python3 scripts/run_nga.py --config configs/whittier_bounds_updatedV1.json --name updatedV1_fa10k
python3 scripts/run_ga.py --config configs/whittier_bounds_updatedV1.json --name updatedV1_fa10k
python3 scripts/run_pso.py --config configs/whittier_bounds_focused.json --name focused_fa10k_pop36
python3 scripts/run_nga.py --config configs/whittier_bounds_focused.json --name focused_fa10k
python3 scripts/run_ga.py --config configs/whittier_bounds_focused.json --name focused_fa10k

echo "All experiments completed!"