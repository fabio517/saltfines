#!/bin/bash
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../../../env.sh"
PY="$PYTHON"
C=S0_cgS_omr_cwdecl_tau0.2_d0
run(){ $PY a6_run.py $C $1 $2 $3 > log_$3.txt 2>&1; }
run 1e-9 1e-11 p9_11 & run 1e-10 1e-11 p10_11 & run 1e-11 1e-11 p11_11 & wait
run 1e-10 1e-13 p10_13 & run 1e-11 1e-13 p11_13 & run 3e-10 1e-13 p3e10_13 & wait
echo FIM > fim.txt
