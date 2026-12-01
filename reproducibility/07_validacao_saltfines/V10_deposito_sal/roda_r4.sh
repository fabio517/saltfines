#!/bin/bash
# V10 r4 - controles g1 (so finos) e g2 (so dissolucao) em 2000 e 4000 celulas, S0 e S1 (auditoria r4, secao 4:
# a atribuicao da deriva de T_a a mecanismos em 4000 celulas pedia g1 e g2 nessa malha). No maximo 2 processos Firedrake.
# Uso:  nohup setsid bash roda_r4.sh > resultados/saltfines/roda_r4.log 2>&1 &
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../env.sh"
export PY="$PYTHON"
cd "$(dirname "$0")"
mkdir -p resultados/saltfines
cat > resultados/saltfines/jobs_r4.txt <<JOBS
g2 S0 4000
g1 S0 4000
g2 S1 4000
g1 S1 4000
g2 S0 2000
g1 S0 2000
g2 S1 2000
g1 S1 2000
JOBS
cat resultados/saltfines/jobs_r4.txt | xargs -P 2 -L 1 bash -c 'for i in 1 2 3; do $PY lanca.py "$@" && break; done' _
echo "RODADAS R4 CONCLUIDAS"
