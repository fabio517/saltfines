#!/bin/bash
# Lote "v": variacoes em torno do caso base do artigo (VISC). Um processo por rodada, destacado do terminal.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../env.sh"
PY="$PYTHON"
for id in vX050 vX000 vB173 vB050 vLF01 vLF25 vBL00 vBL20 vTM002 vTM05 vSA001 vSA002 vSA008 vSA040 vCE0 vN500 vN2000 vDT001 vDT0005; do
  setsid nohup $PY roda.py "$id" > "resultados/logs/$id.log" 2>&1 < /dev/null &
done
