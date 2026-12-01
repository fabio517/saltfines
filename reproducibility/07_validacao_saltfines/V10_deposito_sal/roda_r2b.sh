#!/bin/bash
# V10 r2 - convergencia em dx da zona de atraso: tau = 0.05 com dx = l_cry/20 (720 celulas), S0 e S1.
# Espera roda_r2.sh terminar (no maximo 2 processos Firedrake simultaneos).
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../env.sh"
export PY="$PYTHON"
cd "$(dirname "$0")"
while ! grep -q "RODADAS R2 CONCLUIDAS" resultados/saltfines/roda_r2.log 2>/dev/null; do sleep 30; done
printf "c S0 0.05 20\nc S1 0.05 20\n" | xargs -P 2 -L 1 bash -c 'for i in 1 2 3; do $PY lanca.py "$@" && break; done' _
echo "RODADAS R2B CONCLUIDAS"
