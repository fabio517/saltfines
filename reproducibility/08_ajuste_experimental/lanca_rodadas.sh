#!/bin/bash
# Lanca todas as rodadas de 02_roda.py, 15 processos, um thread cada. Logs em resultados/logs/.
cd "$(dirname "$0")"; mkdir -p resultados/logs
export OMP_NUM_THREADS=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../env.sh"
PY="$PYTHON"
$PY 02_roda.py --lista | xargs -P 15 -I{} sh -c "$PY 02_roda.py {} > resultados/logs/{}.log 2>&1"
