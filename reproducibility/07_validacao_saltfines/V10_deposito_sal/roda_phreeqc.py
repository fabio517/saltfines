# -*- coding: utf-8 -*-
"""V10 - lado PHREEQC: gera e roda pqi/v10_teto_50C.pqi (CLI 3.8.6, pitzer.dat).

Uso:
    python3 gera_pqi.py
    python3 roda_phreeqc.py

Saidas (resultados/): checagem_pqi.json (checar_pqi.py), phreeqc_v10_teto_50C.json/.csv (todas as
linhas do SELECTED_OUTPUT com o rotulo do bloco), saida_phreeqc/ (.pqo e .sel).
Nenhum patch P1/P2 e nenhum Params alterado (nao ha simulacao saltfines neste script).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
SAIDA = os.path.join(AQUI, "resultados", "saida_phreeqc")
TESTE = "V10"


def main():
    man = json.load(open(os.path.join(PQI, "manifesto_pqi.json")))
    checks = {}
    for f in sorted(os.listdir(PQI)):
        if f.endswith(".pqi"):
            ok, txt = vc.checa_ascii(os.path.join(PQI, f))
            checks[f] = {"ok": ok, "saida": txt}
    vc.grava(TESTE, "checagem_pqi", checks, csv=False)
    for nome, info in man.items():
        r = vc.run_pqi(os.path.join(PQI, nome + ".pqi"), info.get("db", "pitzer.dat"), destino=SAIDA)
        linhas = []
        for arq, tab in r["tabelas"].items():
            for row in tab:
                row = dict(row)
                row["_arquivo"] = arq
                if isinstance(row.get("sim"), float):
                    row["bloco"] = info["sim"].get(str(int(row["sim"])), {}).get("bloco", "")
                linhas.append(row)
        vc.grava(TESTE, "phreeqc_" + nome, linhas, meta={"phreeqc_run": r["meta"], "manifesto": info})
        print(f"{nome}: {len(linhas)} linhas, db md5 {r['meta']['db_md5'][:8]}, avisos {r['meta']['n_warning']}")


if __name__ == "__main__":
    main()
