# -*- coding: utf-8 -*-
"""Rodadas de referencia do saltfines para a comparacao com o MRST (2026-11-20). O pacote nao e alterado: so parametros.

Centro: caso base do artigo (VISC de 09_revisao_artigo). Cada rodada desliga parte do modelo para que o que sobra tenha
contrapartida no MRST (black-oil O/G com disgas e vapoil, pasta 10_verificacao_mrst):

    vSAL    sigma_ai = 0, c_e = 0                 sem finos e sem dissolucao mineral: escoamento, secagem e sal
    vAGUA   sigma_ai = 0, c_e = 0, omega_0 = 0    so o nucleo CO2-agua (as equacoes que o black-oil resolve)
    vGSAL, vGAGUA                                 as mesmas, na malha uniforme em ln r de roda_graduada.py
    vGSAL500, vGSAL2000                           vGSAL com 500 e 2000 celulas (dt_max = 0,04 e 0,01)

Saida no leiaute de roda.py, em 10_verificacao_mrst/resultados.
Uso:  OMP_NUM_THREADS=1 python3 roda_referencia.py vSAL [pvi_teste ...]
"""
import sys
import time
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parent / "09_revisao_artigo"))
import roda as R                                # noqa: E402

rid = sys.argv[1]
if rid.startswith("vG"):
    import roda_graduada                        # noqa: E402,F401  (troca R.Model pela malha uniforme em ln r)
R.RES = AQUI / "resultados"
SEM = {"sigma_ai": 0.0, "c_e": 0.0}
R.RODADAS.update({"SAL": dict(SEM), "AGUA": {**SEM, "omega_0": 0.0}, "GSAL": dict(SEM), "GAGUA": {**SEM, "omega_0": 0.0},
                  # convergencia da rodada so com sal na malha uniforme em ln r (passo como em vG500 e vG2000)
                  "GSAL500": {**SEM, "mesh_cells": 500, "dt_max": 0.04}, "GSAL2000": {**SEM, "mesh_cells": 2000, "dt_max": 0.01}})

if __name__ == "__main__":
    if len(sys.argv) > 2:                       # teste curto, sem gravar
        from saltfines import Params
        p = Params(**{**R.CENTRO_V, **R.RODADAS[rid[1:]]})
        m = R.Model(p)
        t0 = time.time()
        for pv in [float(a) for a in sys.argv[2:]]:
            m.advance_to_pvi(pv)
            o = m.observables()
            print(f"pvi {pv} passos {m.n_steps} cortes {m.n_cuts} t {time.time() - t0:.0f} s skin_k {o['skin_k']:.4f} "
                  f"agua {o['water_err']:.3e} sal {o['salt_err']:.2e}", flush=True)
    else:
        R.roda(rid)
