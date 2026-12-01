#!/bin/bash
# Refaz, a partir dos resultados gravados, os numeros (numeros.tex, tabelas/*.tex) e as figuras da versao 0.4, e compila.
# A comparacao com o MRST e as rodadas com pressao capilar (versao 0.4) estao em hidro-geo-quim/CCS_Injetividade/
# 10_verificacao_mrst (LEIA-ME.md); daqui so se leem os resultados.
# As rodadas do caso base e das variacoes ficam em hidro-geo-quim/CCS_Injetividade/09_revisao_artigo (roda.py, lanca_v.sh);
# este script nao roda simulacao nenhuma.
#
# Uso:  ./refaz_tudo.sh          caso base do artigo (rodada VISC: viscosidades de 0,060 e 0,798 mPa s)
#       ./refaz_tudo.sh B0       o mesmo caso com as viscosidades da tese (0,014 e 0,55); as variacoes de um parametro
#                                e a tabela de convergencia so existem em torno de VISC
set -e
cd "$(dirname "$0")"
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../env.sh"
PY="$PYTHON"
export OMP_NUM_THREADS=1
BASE=${1:-VISC}
$PY tempo_de_secagem.py          # c_w em varios estados (PHREEQC)                    -> resultados/tempo_de_secagem.json
$PY fechamentos.py               # coeficiente de dano do sal contra dados secos      -> resultados/fechamentos.json
$PY rostami_gas.py               # permeabilidade efetiva ao CO2 no ensaio            -> resultados/rostami_gas.json
$PY skin_reanalise.py "$BASE"    # skin nos dois mapas, referencia sem dano etc.      -> resultados/skin.json
if [ "$BASE" = VISC ]; then      # o mesmo caso na malha uniforme em ln r (roda_graduada.py): skin no mapa de volume
  $PY skin_reanalise.py vG1000   #                                                    -> resultados/skin_graduada.json
fi
$PY verifica_sensibilidade.py "$BASE"   # verificacao e sensibilidade                 -> resultados/verificacao_sensibilidade.json
$PY mrst.py                     # MRST: comparacao entre codigos e pressao capilar    -> resultados/mrst.json
$PY gera_numeros.py              # tudo isso em macros e tabelas                      -> ../numeros.tex, ../tabelas/*.tex
cd ../figures/scripts
for f in fig_calibration_v2 fig_profiles_v2 fig_skin_v2 fig_displacement_v2 fig_drying_time; do
  if [ "$f" = fig_calibration_v2 ]; then $PY $f.py; else $PY $f.py "$BASE"; fi
done
$PY fig_mrst_comparacao.py      # suplemento: comparacao com o MRST                   -> ../mrst-comparison.pdf
$PY fig_mrst_capilar.py         # suplemento: pressao capilar                         -> ../mrst-capillary.pdf
cd ../..
latexmk -pdf -interaction=nonstopmode -outdir=build main.tex > build/latexmk.log 2>&1
pdftotext build/main.pdf - | grep -o '??[a-zA-Z0-9]*??' | sort -u || true
pdfinfo build/main.pdf | grep Pages
