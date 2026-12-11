#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1
export MPLBACKEND=Agg
export MPLCONFIGDIR=/tmp/oot-continuous-mpl
dir=results/continuous_combined
exec > >(tee -a "$dir/workflow.log") 2>&1
case "${1:-all}" in
    all)
        if [ ! -s "$dir/stationary.jls" ]; then
            julia --threads=16 "$dir/scan.jl"
        fi
        if [ ! -s "$dir/secondary_equilibria.csv" ]; then
            julia --threads=16 "$dir/maps.jl"
        fi
        julia --threads=16 "$dir/trajectories.jl" p3 p4 p5 p2 p1 transverse displaced previous_combined
        ;;
    followup) ;;
    *) exit 2 ;;
esac
julia --threads=16 "$dir/analyze.jl"
python3 "$dir/plot.py"
julia --threads=16 "$dir/followup.jl"
python3 "$dir/plot.py"
