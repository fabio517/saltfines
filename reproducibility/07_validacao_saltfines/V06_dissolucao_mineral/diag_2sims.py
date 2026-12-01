# -*- coding: utf-8 -*-
"""V06 - diagnostico da anomalia das duas simulacoes TRANSPORT no mesmo .pqi (N = 200).
Roda so os dois arquivos novos de pqi/diagnostico/ (ordem trocada [dx, 0] e [dx, dx]); o de ordem [0, dx] ja
foi rodado por roda_phreeqc.py. Nada aqui entra no veredito. Uso: python diag_2sims.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import concurrent.futures as cf
import json
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
NOMES = ["v06_C2_50C_N200_2sims_troca", "v06_C2_50C_N200_2sims_igual"]


def um(nome):
    r = vc.run_pqi(os.path.join(AQUI, "pqi", "diagnostico", nome + ".pqi"), vc.DB_PITZER,
                   destino=os.path.join(AQUI, "resultados", "saida_phreeqc"))
    linhas = [dict(row, _arquivo=a) for a, tab in r["tabelas"].items() for row in tab]
    vc.grava("V06", "phreeqc_" + nome, linhas, meta={"phreeqc_run": r["meta"]})
    return nome, len(linhas), r["meta"]["tempo_s"]


def checa():
    """Acrescenta os dois arquivos novos a resultados/checagem_pqi.json (mesma estrutura de roda_phreeqc.py)."""
    arq = os.path.join(AQUI, "resultados", "checagem_pqi.json")
    d = json.load(open(arq))
    corpo = d["dados"] if "dados" in d else d
    for nome in NOMES:
        ok, txt = vc.checa_ascii(os.path.join(AQUI, "pqi", "diagnostico", nome + ".pqi"))
        corpo["diagnostico/" + nome + ".pqi"] = {"ok": ok, "saida": txt}
    vc.grava("V06", "checagem_pqi", corpo, csv=False)


if __name__ == "__main__":
    checa()
    with cf.ThreadPoolExecutor(max_workers=2) as ex:
        for res in ex.map(um, NOMES):
            print(res, flush=True)
