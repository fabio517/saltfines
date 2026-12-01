# -*- coding: utf-8 -*-
"""V07 - monta LEIAME.md a partir de LEIAME.tpl, resultados/veredito.json (tabela do veredito) e
resultados/tabelas_leiame.md (tabelas de resultados geradas por compara.py).

Uso:  python3 monta_leiame.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import os
import re
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))


def main():
    tpl = open(os.path.join(AQUI, "LEIAME.tpl"), encoding="utf-8").read()
    tab = open(os.path.join(AQUI, "resultados", "tabelas_leiame.md"), encoding="utf-8").read()
    secs = {}
    for m in re.finditer(r"### (TAB_[A-Z0-9_]+)\n(.*?)(?=\n### TAB_|\Z)", tab, flags=re.S):
        secs[m.group(1)] = m.group(2).strip("\n")
    secs["TAB_VEREDITO"] = vc.tabela_veredito_md("V07").strip("\n")
    faltam = [k for k in re.findall(r"\{\{(TAB_[A-Z0-9_]+)\}\}", tpl) if k not in secs]
    if faltam:
        raise SystemExit(f"tabelas ausentes: {faltam}")
    out = re.sub(r"\{\{(TAB_[A-Z0-9_]+)\}\}", lambda m: secs[m.group(1)], tpl)
    open(os.path.join(AQUI, "LEIAME.md"), "w", encoding="utf-8").write(out)
    print("LEIAME.md gerado:", len(out), "caracteres")


if __name__ == "__main__":
    main()
