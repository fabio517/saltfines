#!/bin/bash
# Lanca as rodadas do caso TC em paralelo (um processo Firedrake por rodada) e espera todas.
#   bash lanca_tc.sh            # todas
#   bash lanca_tc.sh TC-B TC-A  # so estas
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../env.sh"
PY="$PYTHON"
mkdir -p resultados/logs
IDS=("$@")
if [ ${#IDS[@]} -eq 0 ]; then
  IDS=(TC-B TC-A TC-A_L12_N120_dt0.02 TC-A_L12_N240_dt0.02 TC-A_L12_N120_dt0.01 TC-A_L12_N240_dt0.01 TC-A_L12_N480_dt0.005)
fi
for id in "${IDS[@]}"; do
  $PY roda_tc.py --id "$id" > "resultados/logs/$id.log" 2>&1 &
done
wait
echo "todas as rodadas terminaram"
