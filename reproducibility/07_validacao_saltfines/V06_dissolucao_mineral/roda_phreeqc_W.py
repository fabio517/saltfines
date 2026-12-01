# -*- coding: utf-8 -*-
"""V06, adendo W - roda as entradas PHREEQC v06_W_*.pqi (CLI 3.8.6, pitzer.dat).

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V06_dissolucao_mineral
    PY=python3
    $PY gera_pqi_W.py
    $PY roda_phreeqc_W.py

Saidas em resultados/: phreeqc_v06_W_N<N>_{a0,adx}.json/.csv, saida_phreeqc/, checagem_pqi_W.json. Nenhum arquivo
anterior e alterado.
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
PQI = os.path.join(AQUI, "pqi")
SAIDA = os.path.join(AQUI, "resultados", "saida_phreeqc")
TESTE = "V06"


def roda_um(nome):
    return nome, vc.run_pqi(os.path.join(PQI, nome + ".pqi"), vc.DB_PITZER, destino=SAIDA)


def main():
    man = json.load(open(os.path.join(PQI, "manifesto_pqi_W.json")))
    checks = {}
    todos = man["arquivos"] + man.get("arquivos_formacao", [])
    for f in todos:
        ok, txt = vc.checa_ascii(os.path.join(PQI, f + ".pqi"))
        checks[f + ".pqi"] = {"ok": ok, "saida": txt}
    vc.grava(TESTE, "checagem_pqi_W", checks, csv=False)
    nomes = sorted(todos, key=lambda n: -os.path.getsize(os.path.join(PQI, n + ".pqi")))
    with cf.ThreadPoolExecutor(max_workers=2) as ex:
        for nome, r in ex.map(roda_um, nomes):
            linhas = []
            for arq, tab in r["tabelas"].items():
                for row in tab:
                    row = dict(row)
                    row["_arquivo"] = arq
                    linhas.append(row)
            vc.grava(TESTE, "phreeqc_" + nome, linhas, meta={"phreeqc_run": r["meta"], "manifesto": man})
            print(f"{nome:28s} {len(linhas):6d} linhas  {r['meta']['tempo_s']:7.1f} s  WARNING={r['meta']['n_warning']}",
                  flush=True)


if __name__ == "__main__":
    main()
