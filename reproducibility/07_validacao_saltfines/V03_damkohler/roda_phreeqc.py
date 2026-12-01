# -*- coding: utf-8 -*-
"""V03 - lado PHREEQC: roda as entradas de pqi/ no CLI 3.8.6 (pitzer.dat) e grava o perfil do ultimo shift.

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V03_damkohler
    python3 gera_c3.py
    python3 roda_phreeqc.py            # todos (cerca de 5 min com 3 processos)
    python3 roda_phreeqc.py c3_N050    # so um arquivo

Patches e substituicoes em tempo de execucao: nenhum (nao ha simulacao saltfines neste script).
Params alterados: nenhum.

Saidas (resultados/):
  phreeqc_<arquivo>.json/.csv   linhas do ultimo shift (celulas 1..N, 3 simulacoes) com
                                Ca, Ca analitico, Ca/Ca_eq e deficit d = 1 - Ca/Ca_eq
  phreeqc_<arquivo>_inicial.csv shift 0 (so para conferencia: Ca = 0)
  saida_phreeqc/                .pqo e .sel de cada rodada
  checagem_pqi.json             saida do checar_pqi.py para cada .pqi
Para a copia da bateria (C3_taxa_linear_bateria) o ultimo shift e o 60 (N = 50).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
SAIDA = os.path.join(AQUI, "resultados", "saida_phreeqc")
TESTE = "V03"
CAEQ = 0.036053


def roda(nome):
    t0 = time.time()
    r = vc.run_pqi(os.path.join(PQI, nome + ".pqi"), vc.DB_PITZER, destino=SAIDA)
    linhas = []
    for arq, tab in sorted(r["tabelas"].items()):
        if not arq.endswith(".sel") and not arq.endswith(".xls"):
            continue
        if not tab:
            continue
        ult = max(row["shift"] for row in tab)
        for row in tab:
            ca = row["Ca_mol/kgw"]
            ya = row["Ca_analit_linear"]
            linhas.append({
                "arquivo": arq, "shift": int(row["shift"]), "ultimo": row["shift"] == ult,
                "Da": row["Da"], "cell": int(row["cell"]), "x_face_m": row["x_face_m"], "t_s": row["t_s"],
                "Ca": ca, "Ca_analit": ya, "Ca_rel": ca / CAEQ, "d": 1.0 - ca / CAEQ,
                "d_analit": 1.0 - ya / CAEQ})
    return nome, linhas, r["meta"], time.time() - t0


def main(nomes):
    todos = sorted(f[:-4] for f in os.listdir(PQI) if f.endswith(".pqi"))
    nomes = nomes or todos
    checks = {}
    for f in todos:
        ok, txt = vc.checa_ascii(os.path.join(PQI, f + ".pqi"))
        checks[f + ".pqi"] = {"ok": ok, "saida": txt}
    vc.grava(TESTE, "checagem_pqi", checks, csv=False)
    nomes = sorted(nomes, key=lambda s: -len(s) * 0 - (int(s[-3:]) if s[-3:].isdigit() else 0), reverse=False)
    nomes = sorted(nomes, key=lambda s: (int(s[-3:]) if s[-3:].isdigit() else 50), reverse=True)
    with ThreadPoolExecutor(max_workers=3) as ex:
        for nome, linhas, meta, dt in ex.map(roda, nomes):
            ult = [l for l in linhas if l["ultimo"]]
            ini = [l for l in linhas if not l["ultimo"]]
            vc.grava(TESTE, "phreeqc_" + nome, ult, meta={"phreeqc_meta": meta, "pqi": nome + ".pqi",
                                                          "tempo_s": dt}, patches=["nenhum"])
            vc.grava(TESTE, "phreeqc_" + nome + "_inicial", ini, csv=True, patches=["nenhum"])
            print(f"{nome}: {len(ult)} linhas do ultimo shift, {dt:.0f} s, avisos={meta['n_warning']}",
                  flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
