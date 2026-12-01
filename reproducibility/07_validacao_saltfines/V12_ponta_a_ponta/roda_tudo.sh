#!/bin/bash
# V12 (r3: inclui S3 redefinida, S3A, a banda de S3 [S3g, S3cwlo, S3cwhi, S3cemin, S3cemax] e A_S3_N500/1000/2000): todas as rodadas saltfines, 2 processos Firedrake por vez, as mais longas primeiro.
# Uso: nohup setsid bash roda_tudo.sh > resultados/saltfines/roda_tudo.log 2>&1 &
# Rodadas com resultados/saltfines/<tag>.npz e .json gravados sao puladas.
export OMP_NUM_THREADS=1
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../env.sh"
PY="$PYTHON"
cd "$(dirname "$0")"
TAGS="L_S2_N400_teto0.05 L_cw02_N800 L_S2_N400 L_S0_N400 L_cw02_N400 L_cw005_N400
A_S3_N2000 A_S0_N2000 A_S1_N2000 A_S1g_N2000 A_so_cs_N2000 A_so_cg1_N2000 A_so_cg2_N2000 A_so_cw_N2000 A_so_ce_N2000
B_S0 B_S1 B_S1g B_so_cs B_so_cg1 B_so_cg2 B_so_cw B_so_ce B_S2 B_S2g B_S2cwlo B_S2cwhi B_S3 B_S3A B_so_ceA B_S3cemin B_S3cemax B_S3g B_S3cwlo B_S3cwhi
A_S0_N1000 A_S1_N1000 A_S1g_N1000 A_so_cs_N1000 A_so_cg1_N1000 A_so_cg2_N1000 A_so_cw_N1000 A_so_ce_N1000
A_S0_N500 A_S1_N500 A_S1g_N500 A_S3_N1000 A_S3_N500 L_S1_N400_pvi0.5
L_S2g_N400 L_S2cwlo_N400 L_S2cwhi_N400"
# a verificacao vem ANTES do redirecionamento: abrir o .log com ">" apagaria o log de uma rodada ja pronta (corrigido na r2)
echo $TAGS | tr ' ' '\n' | xargs -P 2 -I{} sh -c "if [ -f resultados/saltfines/{}.npz ] && [ -f resultados/saltfines/{}.json ]; then echo pulada {}; else $PY lanca_v12.py {} > resultados/saltfines/{}.log 2>&1; echo fim {} \$(date +%H:%M:%S); fi"
echo TODAS_CONCLUIDAS
