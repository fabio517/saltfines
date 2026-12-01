#!/bin/bash
# Auditoria r6: regenera V07 e V12 numa COPIA (rascunho), sem tocar na pasta real, e compara.
# compara.py usa TESTE = "V07"/"V12" (pasta real); na copia o TESTE vira o caminho absoluto da copia.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../../../../env.sh"
S=${1:?pasta de rascunho}; R="$SALTFINES_REPRO_ROOT/07_validacao_saltfines"
PY="$PYTHON"; export OMP_NUM_THREADS=1
cp -a $R/V07_celula0D $S/V07c; sed -i "s|^TESTE = \"V07\"|TESTE = \"$S/V07c\"|" $S/V07c/compara.py
(cd $S/V07c && $PY compara.py >/dev/null && $PY monta_leiame.py)
cp -a $R/V12_ponta_a_ponta $S/V12c; sed -i "s|^TESTE = \"V12\"|TESTE = \"$S/V12c\"|" $S/V12c/compara.py
(cd $S/V12c && $PY compara.py >/dev/null)
cmp $S/V07c/LEIAME.md $R/V07_celula0D/LEIAME.md && echo "V07 LEIAME identico"
cmp $S/V12c/LEIAME.md $R/V12_ponta_a_ponta/LEIAME.md && echo "V12 LEIAME identico"
for t in V07c:V07_celula0D V12c:V12_ponta_a_ponta; do a=${t%%:*}; b=${t##*:}
python3 - "$S/$a/resultados/veredito.json" "$R/$b/resultados/veredito.json" <<'P'
import json,sys
x=json.load(open(sys.argv[1])); y=json.load(open(sys.argv[2])); ks=set()
for p,q in zip(x,y):
    ks|={k for k in set(p)|set(q) if p.get(k)!=q.get(k)}
print(sys.argv[2].split('/')[-3], len(x), len(y), "campos que diferem:", ks)
P
done
for f in $R/V07_celula0D/figuras/*.png; do cmp -s $f $S/V07c/figuras/$(basename $f) && echo "$(basename $f) igual"; done
