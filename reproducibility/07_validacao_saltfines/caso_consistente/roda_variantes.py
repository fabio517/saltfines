# -*- coding: utf-8 -*-
"""Variantes de um parametro do caso base TC-B, com a amostragem e as saidas de roda_controle.py.

    CG-0   c_g = 0: CO2 insoluvel na salmoura. E o `off` do mecanismo dissolucao_co2 do catalogo do
           pacote (physics.py). Sem CO2 dissolvido nao ha acidificacao, e a dissolucao mineral tambem
           para: c_eq = 0 pelo ramo de Python de kinetics.compute_rates
    CE-0   c_e = 0: so a dissolucao mineral desligada, com o CO2 ainda dissolvendo. A diferenca entre
           CG-0 e CE-0 isola o efeito do flash sem CO2 dissolvido (salmoura sem inchamento nem diluicao)

O c_s continua o do caso base, na base de salmoura saturada de CO2 (0,1441). Na salmoura sem CO2 o
PHREEQC da 0,1487 (V01, c_s_cr): em CG-0 o inicio da cristalizacao fica cerca de 3 % adiantado.

Referencia: CP-vazao (TC-B). Saidas: resultados/<id>.json e resultados/<id>.npz, no leiaute de
roda_controle.py, que analisa_umidade.metricas le.

Uso (um processo por rodada; OMP_NUM_THREADS=1):
    PY=python3
    $PY roda_variantes.py CG-0
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

from saltfines import Model, Params

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
sys.path.insert(0, str(AQUI.parent))                    # harness_saltfines
import harness_saltfines as H                           # noqa: E402
from roda_controle import CHAVES, alvos, revisao        # noqa: E402

RODADAS = {
    "CG-0": {"c_g": 0.0},
    "CE-0": {"c_e": 0.0},
}


def roda(rid):
    mudancas = RODADAS[rid]
    p = Params(mesh_cells=1000, **mudancas)
    base = Params(mesh_cells=1000)
    assert p.replace(**{k: getattr(base, k) for k in mudancas}) == base, "a rodada deixou de ser o TC-B"
    m = Model(p)
    t0 = time.time()
    amostras = [{**{k: m.observables()[k] for k in CHAVES}, "passos": 0}]
    perfis = []
    for alvo in alvos():
        m.advance_to_pvi(alvo)
        obs = m.observables()
        amostras.append({**{k: obs[k] for k in CHAVES}, "passos": m.n_steps})
        perfis.append(H.snapshot(m, extra_rates=True))
        print(f"{rid} PVI {obs['pvi']:7.3f} | RD_ap {obs['RD_ap']:6.3f} | s_ap {obs['skin_ap']:7.3f} | "
              f"s {obs['skin_k']:8.3f} | frente seca {H.dry_front(m):6.3f} | passos {m.n_steps} | "
              f"cortes {m.n_cuts}", flush=True)
    RES.mkdir(exist_ok=True)
    d = {"x": H.x_centres(m), "amostra_t": np.array([s["t"] for s in perfis])}
    for nome in perfis[0]:
        if nome not in ("t", "pvi", "x"):
            d["p_" + nome] = np.stack([np.asarray(s[nome]) for s in perfis])
    np.savez_compressed(RES / f"{rid}.npz", **d)
    saida = RES / f"{rid}.json"
    saida.write_text(json.dumps({
        "id": rid, "mudancas": mudancas, "params": p.to_dict(), "saltfines": revisao(),
        "L": p.domain_length, "N": p.mesh_cells, "inv0_water": m._inv0["inv_water"],
        "tempo_s": time.time() - t0, "passos": m.n_steps, "cortes": m.n_cuts,
        "amostras": amostras}, indent=1), encoding="utf-8")
    print(f"{rid}: {m.n_steps} passos, {m.n_cuts} cortes, {time.time() - t0:.0f} s -> {saida}")


if __name__ == "__main__":
    roda(sys.argv[1])
