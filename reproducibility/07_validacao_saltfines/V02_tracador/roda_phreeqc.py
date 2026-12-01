# -*- coding: utf-8 -*-
"""V02 - lado PHREEQC: roda todas as entradas de pqi/ (CLI 3.8.6, pitzer.dat) e grava os resultados.

Uso:
    export OMP_NUM_THREADS=1
    cd .../07_validacao_saltfines/V02_tracador
    python3 gera_c1.py      # uma vez
    python3 roda_phreeqc.py

Patches e Params: nenhum (nao ha simulacao saltfines aqui).
Saidas (resultados/):
  checagem_pqi.json            checar_pqi.py para cada .pqi (ASCII, DATABASE absoluto, ...)
  phreeqc_<entrada>.csv/.json  todas as linhas do SELECTED_OUTPUT (sim, alpha, shift, cell, x, t, c)
  saida_phreeqc/               .pqo e .sel de cada rodada
  bateria_local_vs_armazenada.json   rerodada local de C1_tracador_degrau.pqi (cenario da bateria, 60 C,
                               148,04 atm) contra o CSV armazenado da bateria (PHREEQCi 3.9)
"""
import json
import os
import sys

import numpy as np

import v02_util as U
from v02_util import vc


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--so-bateria":
        ancora_bateria()
        return
    man = json.load(open(os.path.join(U.PQI, "manifesto_pqi.json")))
    saida = os.path.join(U.RES, "saida_phreeqc")
    checks = {}
    for f in sorted(os.listdir(U.PQI)):
        if f.endswith(".pqi"):
            ok, txt = vc.checa_ascii(os.path.join(U.PQI, f))
            checks[f] = {"ok": ok, "saida": txt}
    vc.grava(U.TESTE, "checagem_pqi", checks, csv=False)
    print("checar_pqi:", sum(v["ok"] for v in checks.values()), "de", len(checks), "aprovados")

    for nome, info in man.items():
        r = vc.run_pqi(os.path.join(U.PQI, nome + ".pqi"), vc.DB_PITZER, destino=saida)
        linhas = [dict(row) for row in r["tabela"]]
        meta = {"manifesto": info, "phreeqc_run": r["meta"]}
        vc.grava(U.TESTE, "phreeqc_" + nome, linhas, meta=meta)
        print(f"{nome}: {len(linhas)} linhas, {r['meta']['tempo_s']} s")

    ancora_bateria()


def ancora_bateria():
    """Rerodada local de C1_tracador_degrau.pqi (cenario da bateria) contra o CSV armazenado (5 algarismos)."""
    import csv
    novo = np.array([[row["sim"], row["alpha_m"], row["shift"], row["cell"], row["C_C0"]]
                     for row in vc.run_pqi(os.path.join(U.PQI, "c1_bateria_degrau.pqi"), vc.DB_PITZER)["tabela"]])
    with open(U.C1_CSV) as fh:
        velho = np.array([[float(r_[k]) for k in ("sim", "alpha_m", "shift", "cell", "C_C0")] for r_ in csv.DictReader(fh)])
    assert len(novo) == len(velho) and np.allclose(novo[:, :4], velho[:, :4]), "linhas/indices diferentes"
    dif = float(np.max(np.abs(novo[:, 4] - velho[:, 4])))
    vc.grava(U.TESTE, "bateria_local_vs_armazenada",
             {"n_linhas_local": len(novo), "n_linhas_armazenado": len(velho), "max_abs_dif_C_C0": dif,
              "arquivo_armazenado": U.C1_CSV,
              "nota": "armazenado: PHREEQCi 3.9, 5 algarismos significativos; local: CLI 3.8.6 (pitzer.dat)"}, csv=False)
    print("bateria local x armazenada: max |dC/C0| =", dif)


if __name__ == "__main__":
    main()
