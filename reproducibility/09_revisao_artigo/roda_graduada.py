# -*- coding: utf-8 -*-
"""Caso base do artigo (centro VISC) em malha uniforme em ln r no mapa que preserva volume (revisao cega, rodada 2).

O pacote saltfines nao e alterado: Model(p, mesh=...) ja aceita a malha. A malha e a IntervalMesh de N celulas com os
vertices movidos para

    r_i = r_w (r_s/r_w)^(i/N),     x_i = L (r_i^2 - r_w^2) / (r_s^2 - r_w^2),

de modo que cada celula tem o mesmo peso ln(r_{i+1}/r_i) = ln(r_s/r_w)/N na integral do skin sob o mapa de volume. Com a
malha uniforme em x a primeira celula tinha 33, 26 e 20 % desse peso (500, 1000 e 2000 celulas) e o skin nao convergia.

Rodadas: vG500, vG1000, vG2000 (dt_max = 0,04; 0,02; 0,01, como N500, VISC e N2000). Saida no leiaute de roda.py.
Uso:  OMP_NUM_THREADS=1 python3 roda_graduada.py vG1000 [pvi_teste]
"""
import sys

import firedrake as fd
import numpy as np

import roda as R
from saltfines import Model

R.RODADAS.update({"G500": {"mesh_cells": 500, "dt_max": 0.04}, "G1000": {}, "G2000": {"mesh_cells": 2000, "dt_max": 0.01},
                  "G4000": {"mesh_cells": 4000, "dt_max": 0.005},
                  # malha graduada de 1000 celulas: cristalizacao dez vezes mais rapida, e passo pela metade
                  "G1000TS002": {"tau_salt": 0.02}, "G1000DT001": {"dt_max": 0.01}})


def malha_log_r(p):
    rw, rs, L, n = p.r_w, p.r_skin, p.domain_length, p.mesh_cells
    m = fd.IntervalMesh(n, L)
    xi = m.coordinates.dat.data_ro.copy() / L
    r = rw * (rs / rw) ** xi
    m.coordinates.dat.data[:] = L * (r ** 2 - rw ** 2) / (rs ** 2 - rw ** 2)
    return m


R.Model = lambda p: Model(p, mesh=malha_log_r(p))

if __name__ == "__main__":
    if len(sys.argv) > 2:                       # teste curto: so ate pvi_teste, sem gravar
        import time
        from saltfines import Params
        rid = sys.argv[1]
        mud = {**R.CENTRO_V, **R.RODADAS[rid[1:]]}
        if "dt_max" in mud:
            mud["dt_init"] = min(Params().dt_init, mud["dt_max"])
        p = Params(**mud)
        m = R.Model(p)
        x = m.x[m.order]
        print("celulas", len(x), "dx min", np.diff(x).min(), "dx max", np.diff(x).max(), flush=True)
        t0 = time.time()
        for pv in [float(a) for a in sys.argv[2:]]:
            m.advance_to_pvi(pv)
            o = m.observables()
            print(f"pvi {pv} passos {m.n_steps} cortes {m.n_cuts} t {time.time() - t0:.0f} s skin_k {o['skin_k']:.4f} "
                  f"agua {o['water_err']:.3e} sal {o['salt_err']:.2e}", flush=True)
    else:
        R.roda(sys.argv[1])
