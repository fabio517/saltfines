#!/bin/bash
# V10 - todas as rodadas saltfines, no maximo 2 processos Firedrake simultaneos (xargs -P 2).
# Uso:  nohup setsid bash roda_tudo.sh > resultados/saltfines/roda_tudo.log 2>&1 &
# Cada rodada concluida (npz + json em resultados/saltfines/) e pulada; ate 3 tentativas por rodada.
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../env.sh"
export PY="$PYTHON"
cd "$(dirname "$0")"
mkdir -p resultados/saltfines
cat > resultados/saltfines/jobs.txt <<JOBS
a S0 2000
a S1 2000
a S1g 2000
c S0 0.025 5
c S1 0.025 5
c S0 0.05 10
c S1 0.05 10
a S0 1000
a S1 1000
a S1g 1000
d S0 1600
c S0 0.05 5
c S1 0.05 5
b S0
b S1
b S1g
a S0 500
a S1 500
a S1g 500
d S0 800
d S1 800
d S1g 800
d S0 400
c S0 0.1 5
c S1 0.1 5
c S0 0.2 5
c S1 0.2 5
e S0
e S1
trunc
f S0 1000
f S1 1000
f S1g 1000
f S0 500
f S1 500
f S1g 500
g1 S1 1000
g2 S1 1000
g1 S0 1000
g2 S0 1000
g1 S1 500
g2 S1 500
g1 S0 500
g2 S0 500
f S0 2000
f S1 2000
f S1g 2000
f S2 500
e S0
e S1
JOBS
cat resultados/saltfines/jobs.txt | xargs -P 2 -L 1 bash -c 'for i in 1 2 3; do $PY lanca.py "$@" && break; done' _
echo "TODAS AS RODADAS CONCLUIDAS"
