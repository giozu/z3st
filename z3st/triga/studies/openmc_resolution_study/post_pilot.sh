#!/usr/bin/env bash
# Run only analyses and stationary Z3ST solves after the selected pilot passes.
set -euo pipefail
case_name="$1"
option="${2:-A}"
case "$case_name" in
  fe101) directory=fe101_10x20 ;;
  fe103) directory=fe103_3x20 ;;
  *) exit 2 ;;
esac
study_dir="$(cd "$(dirname "$0")" && pwd)"
openmc_python="${OPENMC_PYTHON:-/home/simone/miniconda3/envs/openmc/bin/python}"
z3st_python="${Z3ST_PYTHON:-/home/simone/miniconda3/envs/z3st/bin/python}"
work_dir="${OPENMC_STUDY_WORK:-$study_dir}"
pilot="$work_dir/$directory/$option"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$work_dir/cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$work_dir/cache/matplotlib}"
mkdir -p "$work_dir/results"
UCX_TLS=self "$openmc_python" -B "$study_dir/analyze.py" "$case_name" "$option" > "$pilot/analysis.log" 2>&1
"$z3st_python" -B "$study_dir/plot_profiles.py" "$case_name" "$option"
"$z3st_python" -B "$study_dir/couple.py" "$case_name" "$option" > "$pilot/z3st.log" 2>&1
