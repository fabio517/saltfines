#!/bin/bash
# Regenerates, from the stored simulation results, every number (numeros.tex), table (tabelas/*.tex) and data figure of
# the IJGGC article (manuscript v0.9). No simulation is run. Takes about 90 s on one core.
#
# Usage:   ./reproduce_article.sh            article base case (run VISC)
#          ./reproduce_article.sh B0         same case with the thesis viscosities (numbers only; the one-parameter
#                                            variations and the convergence table exist only around VISC)
# Output:  $SALTFINES_REPRO_OUTPUT (default reproducibility/output):
#            numeros.tex, tabelas/*.tex, analise/resultados/*.json, figures/*.pdf (+ previews/*.png), log/*.log
#          and, at the end, a comparison of numeros.tex and tabelas/ with the copies used by the manuscript
#          (article/reference/).
# Needs:   python3 with numpy, scipy, matplotlib and the saltfines package importable (pip install, or SALTFINES_SRC);
#          PHREEQC 3.8.6 + pitzer.dat for tempo_de_secagem.py (if PHREEQC is not found, the stored
#          tempo_de_secagem.json is used instead and a warning is printed); pdflatex (optional) for regions.pdf.
# Settings: env.sh (PYTHON, PHREEQC, PHREEQC_DATABASE_DIR, SALTFINES_SRC, SALTFINES_REPRO_OUTPUT, ...).
set -e
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/env.sh"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
BASE=${1:-VISC}
OUT="$SALTFINES_REPRO_OUTPUT"
LOG="$OUT/log"
mkdir -p "$OUT/analise/resultados" "$OUT/tabelas" "$OUT/figures/previews" "$LOG"
PY="$PYTHON"
run() {   # run <dir> <script> [args]: one step, log in $LOG/<script>.log
  local d=$1 s=$2; shift 2
  local t0=$(date +%s)
  if (cd "$d" && "$PY" "$s" "$@") > "$LOG/${s%.py}${1:+_$1}.log" 2>&1; then
    printf '  %-28s %4ds\n' "$s $*" $(( $(date +%s) - t0 ))
  else
    echo "FAILED: $s $* (see $LOG/${s%.py}${1:+_$1}.log)"; tail -20 "$LOG/${s%.py}${1:+_$1}.log"; exit 1
  fi
}
echo "saltfines: $("$PY" -c 'import saltfines, os; print(os.path.dirname(saltfines.__file__))' 2>/dev/null || echo 'NOT IMPORTABLE (set SALTFINES_SRC or pip install)')"
echo "output:    $OUT"

A="$SALTFINES_REPRO_ROOT/article/analise"
echo "1/3 analysis (article/analise -> $OUT/analise/resultados)"
if command -v "$PHREEQC" > /dev/null 2>&1 && [ -f "$PHREEQC_DATABASE_DIR/pitzer.dat" ]; then
  run "$A" tempo_de_secagem.py            # c_w at several states (PHREEQC)
else
  echo "  WARNING: PHREEQC ($PHREEQC) or $PHREEQC_DATABASE_DIR/pitzer.dat not found: using the stored tempo_de_secagem.json"
  cp "$A/resultados/tempo_de_secagem.json" "$OUT/analise/resultados/"
fi
run "$A" fechamentos.py                   # salt damage coefficient against dry core-flood data
run "$A" rostami_gas.py                   # effective CO2 permeability in the core flood
run "$A" skin_reanalise.py "$BASE"        # skin in both radial maps
if [ "$BASE" = VISC ]; then
  run "$A" skin_reanalise.py vG1000       # same case on the grid uniform in ln r
fi
# verification and one-parameter sensitivity: needs the complete outputs of the 26 runs of 09_revisao_artigo (about
# 200 MB, not in this repository; regenerate them with 09_revisao_artigo/lanca.sh, lanca_v.sh and roda_graduada.py,
# see README). Without them the stored verificacao_sensibilidade.json is used.
SENS="B0 VISC vB173 vBL00 vBL20 vCE0 vDT0005 vDT001 vG1000 vG1000DT001 vG1000TS002 vG2000 vG500 vLF01 vLF25 vN2000 vN500
      vSA001 vSA002 vSA008 vSA040 vTM002 vTM05 vTS002 vX000 vX050"
falta=""; for r in $SENS; do [ -f "$SALTFINES_REPRO_ROOT/09_revisao_artigo/resultados/$r.npz" ] || falta="$falta $r"; done
if [ -z "$falta" ]; then
  run "$A" verifica_sensibilidade.py "$BASE"
else
  echo "  NOTE: run outputs missing in 09_revisao_artigo/resultados ($(echo $falta | wc -w) of 26):"
  echo "        using the stored verificacao_sensibilidade.json (article/analise/resultados)"
  cp "$A/resultados/verificacao_sensibilidade.json" "$OUT/analise/resultados/"
fi
run "$A" mrst.py                          # MRST comparison and capillary-pressure runs
run "$A" gera_numeros.py                  # -> numeros.tex, tabelas/*.tex, numeros.json

echo "2/3 figures (article/figures/scripts -> $OUT/figures)"
F="$SALTFINES_REPRO_ROOT/article/figures/scripts"
if [ "$BASE" = VISC ]; then
  run "$F" fig_profiles_v3.py             # profiles-v3.pdf      (main text)
  run "$F" fig_skin_v3.py                 # skin-v3.pdf          (main text)
  run "$F" fig_drying_time_v4.py          # drying-time-v4.pdf   (main text)
  run "$F" fig_displacement_v2.py         # displacement-v2.pdf  (supplement)
  run "$F" fig_mrst_comparacao.py         # mrst-comparison.pdf  (main text)
  run "$F" fig_mrst_capilar.py            # mrst-capillary.pdf   (supplement)
else
  echo "  figures are drawn for the article base case only (VISC); skipped"
fi
if command -v pdflatex > /dev/null 2>&1; then  # schematic (TikZ, no data)
  (cd "$SALTFINES_REPRO_ROOT/article/figures" && pdflatex -interaction=nonstopmode -halt-on-error \
     -output-directory "$OUT/figures" regions.tex > "$LOG/regions.log" 2>&1) && echo "  regions.tex -> regions.pdf" \
     || echo "  WARNING: regions.tex did not compile (see $LOG/regions.log)"
  rm -f "$OUT/figures/regions.aux" "$OUT/figures/regions.log"
fi

echo "3/3 comparison with the manuscript copies (article/reference)"
REF="$SALTFINES_REPRO_ROOT/article/reference"
ok=1
for f in numeros.tex $(cd "$REF" && ls tabelas/*.tex); do
  if cmp -s "$REF/$f" "$OUT/$f"; then echo "  identical  $f"; else echo "  DIFFERS    $f"; ok=0; fi
done
[ $ok = 1 ] || echo "  (differences: diff -u $REF/numeros.tex $OUT/numeros.tex; see README, section 'Known differences')"
echo "figures:"; ls -1 "$OUT/figures"/*.pdf | sed 's|^|  |'
