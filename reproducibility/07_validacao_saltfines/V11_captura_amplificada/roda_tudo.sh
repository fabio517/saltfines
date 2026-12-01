#!/bin/bash
# V11 - campanha completa do lado saltfines: duas cadeias sequenciais (2 processos Firedrake no maximo).
# Uso: nohup setsid bash roda_tudo.sh > resultados/roda_tudo.log 2>&1 &
export OMP_NUM_THREADS=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../env.sh"
PY="$PYTHON"
cd "$SALTFINES_REPRO_ROOT/07_validacao_saltfines/V11_captura_amplificada"
mkdir -p resultados
$PY extrai_perfis.py > resultados/extrai_perfis.log 2>&1
( for b in A Z; do $PY roda_saltfines.py --bloco $b; done > resultados/cadeia1.log 2>&1; echo FIM1 >> resultados/cadeia1.log ) &
( for b in G T S; do $PY roda_saltfines.py --bloco $b; done > resultados/cadeia2.log 2>&1; echo FIM2 >> resultados/cadeia2.log ) &
wait
echo FIM_TUDO
