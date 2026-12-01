#!/bin/bash
# Segunda leva: serie de Yusof com inventario de finos reduzido. 5 processos, um thread cada.
cd "$(dirname "$0")"; mkdir -p resultados/logs
export OMP_NUM_THREADS=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../env.sh"
PY="$PYTHON"
printf "%s\n" Y_6000_sai004 Y_30000_sai004 Y_100000_sai004 Y_0_sai002 Y_0_sai008 | xargs -P 5 -I{} sh -c "$PY 02_roda.py {} > resultados/logs/{}.log 2>&1"
