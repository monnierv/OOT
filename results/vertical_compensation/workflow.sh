#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/oot-compensation-mpl
dir=results/vertical_compensation
if [[ "${1:-all}" == all ]]; then
    julia --threads=6 "$dir/scan.jl"
    julia --threads=6 "$dir/expanded.jl"
fi
julia "$dir/export_mechanics.jl"
python3 "$dir/plot.py"
julia --threads=8 "$dir/trajectories.jl"
python3 "$dir/plot.py" "$dir/imbalance_2percent"
