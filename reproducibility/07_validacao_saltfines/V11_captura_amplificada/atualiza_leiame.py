# -*- coding: utf-8 -*-
"""V11 - insere em LEIAME.md (entre <!-- VEREDITO:INICIO --> e <!-- VEREDITO:FIM -->) a tabela gerada de resultados/veredito.json.
Uso: python3 atualiza_leiame.py   (depois de compara.py)"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import os
import sys
sys.path.insert(0, (RP.CCS_STR + "/07_validacao_saltfines"))
from comum import vcomum as vc
aqui = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(aqui, "LEIAME.md")
t = open(p, encoding="utf-8").read()
a, b = "<!-- VEREDITO:INICIO -->", "<!-- VEREDITO:FIM -->"
i, j = t.index(a) + len(a), t.index(b)
t = t[:i] + "\n" + vc.tabela_veredito_md("V11") + t[j:]
open(p, "w", encoding="utf-8").write(t)
print("LEIAME.md atualizado")
