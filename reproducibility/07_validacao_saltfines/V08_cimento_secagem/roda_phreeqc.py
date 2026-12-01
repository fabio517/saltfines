# -*- coding: utf-8 -*-
"""V08 - lado PHREEQC: roda as entradas de pqi/ no CLI 3.8.6 com pitzer.dat e grava as tabelas em resultados/.

Uso:
    export OMP_NUM_THREADS=1
    python3 gera_pqi.py       # (uma vez) escreve pqi/ e confere ASCII
    python3 roda_phreeqc.py   # ~10 s

Saidas: resultados/phreeqc_<nome>.csv e .json (tabela completa + metadados: versao, md5 do banco, avisos).
Nenhum Params/patch aqui (lado PHREEQC).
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
TESTE = "V08"


def main():
    man = json.load(open(os.path.join(PQI, "manifesto_pqi.json")))
    for nome, info in man.items():
        caminho = os.path.join(PQI, nome + ".pqi")
        ok, txt = vc.checa_ascii(caminho, levantar=True)
        r = vc.run_pqi(caminho, vc.DB_PITZER, destino=os.path.join(AQUI, "resultados", "saida_phreeqc", nome))
        vc.grava(TESTE, f"phreeqc_{nome}", r["tabela"], meta={"phreeqc_run": r["meta"], "manifesto": {
            k: v for k, v in info.items() if k not in ("dn", "f")}, "checar_pqi": txt[-300:]})
        print(nome, len(r["tabela"]), "linhas;", r["meta"]["n_warning"], "avisos; ", round(r["meta"]["tempo_s"], 1), "s",
              flush=True)


if __name__ == "__main__":
    main()
