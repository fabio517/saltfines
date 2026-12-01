#!/bin/bash
# V10 r2 - rodadas de 4000 celulas (series a e f), no maximo 2 processos Firedrake simultaneos.
# Uso:  nohup setsid bash roda_r2.sh > resultados/saltfines/roda_r2.log 2>&1 &
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../env.sh"
export PY="$PYTHON"
cd "$(dirname "$0")"
mkdir -p resultados/saltfines
cat > resultados/saltfines/jobs_r2.txt <<JOBS
a S0 4000
f S0 4000
a S1 4000
f S1 4000
a S1g 4000
f S1g 4000
JOBS
cat resultados/saltfines/jobs_r2.txt | xargs -P 2 -L 1 bash -c 'for i in 1 2 3; do $PY lanca.py "$@" && break; done' _
echo "RODADAS R2 CONCLUIDAS"
