# -*- coding: utf-8 -*-
"""CO2 umidificado, ou com agua livre, na corrente injetada do caso base TC-B.

O `c_inlet` do saltfines e o fluxo fracionario do componente CO2 imposto na entrada, a fracao
volumetrica de CO2 na corrente injetada. O resto, 1 - c_inlet, entra como agua sem sal, sem finos e
sem mineral dissolvido (as demais equacoes tem fluxo de entrada nulo). Pelo flash do pacote, com
c_w = agua que o gas carrega em equilibrio com a salmoura:

    1 - c_w < c_inlet <= 1   gas subsaturado em agua, umidade relativa h = (1 - c_inlet)/c_w
    c_inlet = 1 - c_w        gas saturado em agua (h = 1)
    c_inlet < 1 - c_w        gas saturado mais agua liquida doce

Rodadas (TC-B = Params(), 1000 celulas, ate 10 PVI, vazao imposta, a amostragem de
roda_controle.py; a referencia seca, h = 0, e a CP-vazao ja gravada):

    UM-h0.25 ... UM-h1.00   CO2 com vapor de agua, umidade relativa h
    UM-l2cw                 agua total 2 c_w: o gas saturado e mais c_w de agua liquida (0,31 % em volume)
    UM-l1pc                 1 % de agua em volume, nas condicoes do reservatorio

Saidas como em roda_controle.py: resultados/<id>.json (Params, revisao, amostras) e resultados/<id>.npz
(perfis em cada amostra). O balanco de agua do Model so contabiliza saidas, de modo que com
c_inlet < 1 o `water_err` inclui a agua injetada; o .json grava o inventario inicial de agua para que
a analise desconte a entrada, (1 - c_inlet) u t.

Uso (um processo por rodada; OMP_NUM_THREADS=1):
    PY=python3
    $PY roda_umidade.py UM-h0.50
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

C_W = Params().c_w
RODADAS = {
    **{f"UM-h{h:.2f}": {"c_inlet": 1.0 - h * C_W} for h in (0.25, 0.50, 0.75, 0.90, 1.00)},
    "UM-l2cw": {"c_inlet": 1.0 - 2.0 * C_W},
    "UM-l1pc": {"c_inlet": 0.99},
}


def roda(rid):
    p = Params(mesh_cells=1000, **RODADAS[rid])
    assert p.replace(c_inlet=1.0) == Params(mesh_cells=1000), "a rodada deixou de ser o TC-B"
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
              f"s {obs['skin_k']:8.3f} | frente seca {H.dry_front(m):6.3f} | passos {m.n_steps}",
              flush=True)
    RES.mkdir(exist_ok=True)
    d = {"x": H.x_centres(m), "amostra_t": np.array([s["t"] for s in perfis])}
    for nome in perfis[0]:
        if nome not in ("t", "pvi", "x"):
            d["p_" + nome] = np.stack([np.asarray(s[nome]) for s in perfis])
    np.savez_compressed(RES / f"{rid}.npz", **d)
    saida = RES / f"{rid}.json"
    saida.write_text(json.dumps({
        "id": rid, "params": p.to_dict(), "saltfines": revisao(),
        "L": p.domain_length, "N": p.mesh_cells,
        "umidade_relativa": (1.0 - p.c_inlet) / p.c_w,
        "inv0_water": m._inv0["inv_water"],
        "tempo_s": time.time() - t0, "passos": m.n_steps, "cortes": m.n_cuts,
        "amostras": amostras}, indent=1), encoding="utf-8")
    print(f"{rid}: {m.n_steps} passos, {time.time() - t0:.0f} s -> {saida}")


if __name__ == "__main__":
    roda(sys.argv[1])
