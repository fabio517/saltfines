#!/bin/bash
# Lanca todas as rodadas em paralelo, um processo por rodada (24 CPUs). Logs em resultados/logs/<id>.log
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../env.sh"
PY="$PYTHON"
for id in ${@:-$($PY roda.py --lista)}; do
  nohup $PY roda.py "$id" > "resultados/logs/$id.log" 2>&1 &
done
wait
