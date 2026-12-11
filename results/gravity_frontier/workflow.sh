#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/gravity-frontier-mpl
dir=results/gravity_frontier
if [[ "${1:-all}" == all ]]; then
    julia --threads=8 "$dir/scan.jl"
fi
python3 "$dir/plot.py"
julia --threads=16 "$dir/run.jl"
python3 "$dir/plot.py"
