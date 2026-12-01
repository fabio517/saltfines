# -*- coding: utf-8 -*-
"""V09 [revisao 1] - checagem de M1: frente de secagem 1D com S0 (Params.legado()), c_g = 0, c_w = 0,08, tau = 0,2,
L = 100, N = 200 e 400, salmoura residual saturada em CO2 (P2), velocidade pelo inventario de agua
int(1 - S_l/s_wr)dx ajustado em t = 10..30 (receita de M1 secao 3.e). M1 reporta 0,508 (dx = 0,5) e 0,496 (dx = 0,25).

Params alterados em relacao a Params.legado(), o padrao do pacote ate 16/10/2026: domain_length = 100, mesh_cells = N, c_g = 0, c_e = 0, sigma_ai = 0,
alpha_diss = 0, c_w = 0,08 (padrao), tau_salt = 0,2 (padrao), tau_strand = 0,05, dt_max = 0,02 (padrao).
Patch: P2 (set_state com residual_brine_state), nenhum P1.
Uso: export OMP_NUM_THREADS=1; python checa_M1.py   (grava resultados/m1_check.json)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

import numpy as np

sys.path.insert(0, (RP.CCS_STR + "/07_validacao_saltfines"))
import harness_saltfines as H  # noqa: E402
from saltfines import Params  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
out = {}
for N in (200, 400):
    p = Params.legado(domain_length=100.0, mesh_cells=N, c_g=0.0, c_e=0.0, sigma_ai=0.0, alpha_diss=0.0)
    cw, s = p.c_w, p.s_wr
    om = p.omega_0
    phi0 = p.porosidade
    Da = s * (1 - om) + cw * (1 - s)
    Db = s + cw * (1 - s)
    va, vb = cw / (phi0 * Da), cw / (phi0 * Db)
    m = H.build_model(p)
    H.set_state(m, **H.residual_brine_state(p, S_l=s, omega=om))
    dx = p.dx
    T, XI = [], []
    while m.t < 30.0 - 1e-9:
        m.step(min(m.dt_next, p.dt_max, 30.0 - m.t))
        sl = m.field("S_l")[m.order]
        T.append(m.t)
        XI.append(float(np.sum(1.0 - sl / s) * dx))
    T, XI = np.array(T), np.array(XI)
    k = (T >= 10.0) & (T <= 30.0)
    v = float(np.polyfit(T[k], XI[k], 1)[0])
    out[str(N)] = dict(N=N, dx=dx, v_int=v, v_a=va, v_b=vb, beta_f=(va - v) / (va - vb), n_steps=m.n_steps,
                       n_cuts=m.n_cuts, dt_cap=p.dt_max, t_fim=m.t, params=p.to_dict())
    print(N, v, out[str(N)]["beta_f"], m.n_cuts, flush=True)
json.dump(out, open(os.path.join(AQUI, "resultados", "m1_check.json"), "w"), indent=1)
