# -*- coding: utf-8 -*-
"""Auditoria r3: rodadas Firedrake curtas (ate 3 passos depois do inicio) com f* FORA da grade de passos,
em posicao eps (fracao do passo) escolhida, para testar a afirmacao 'com f* fora da grade a razao <= 1'.
Mesmos Params da rodada de referencia (lidos do json gravado pelo executor); so muda dt.
Patch: P2 set_state(**residual_brine_state(p, omega=omega_r)). P1 nao usado. Nada e gravado em series/.
Uso: OMP_NUM_THREADS=1 venv-python a3_onset_eps.py <id_referencia> <eps> [<nivel_extra>]
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, math, os, sys
import numpy as np
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
import harness_saltfines as H
from saltfines import Params

S = RAIZ + "/V07_celula0D/resultados/series"
ref, eps = sys.argv[1], float(sys.argv[2])
meta = json.load(open(f"{S}/{ref}.json"))
pp, c = meta["params"], meta["caso"]
cs, cg, cw, om, tau = pp["c_s"], pp["c_g"], pp["c_w"], c["omega_r"], pp["tau_salt"]
a = 1 - cw - cg
phi0, dx, u, swr = 0.3, 0.5, 1.0, 0.558
tsec = phi0 * dx * swr * a / (u * cw)
fs = 1 - om / cs
N0 = round(tsec / meta["dt"])                       # passos por t_seca,est da rodada de referencia
k = math.floor(fs * N0)
N = (k + eps) / fs                                  # f* = (k + eps)/N  -> fracao eps dentro do passo k+1
dt = tsec / N
p = Params.legado(**{kk: pp[kk] for kk in ("domain_length", "mesh_cells", "c_inlet", "c_s", "omega_0", "c_g", "c_w", "c_e",
                                    "sigma_ai", "alpha_diss", "tau_salt", "tau_strand")},
           dt_init=dt, dt_max=dt, dt_min=min(1e-7, dt))
m = H.build_model(p)
H.set_state(m, **H.residual_brine_state(p, omega=om))
i0 = int(m.order[0]); I = H.IDX


def cel():
    Z = [f.dat.data_ro for f in m.Z.subfunctions]
    C, Y, A, Sa = (float(Z[I[n]][i0]) for n in ("C", "Y", "A", "Sa"))
    phi = max(phi0 - Sa, phi0 * p.phi_min_ratio); q = max(1 - A, p.q_floor)
    z = min(max(C / q, 0), 1); sh = min(max((z - cg) / a, 0), 1); Sl = (1 - sh) * q
    return Sl, phi * (Y - cs * Sl)


h = dt * cw * u / (a * phi0 * dx * swr)
n, cortes, on, fV = 0, 0, None, []
while True:
    got = m.step(dt); n += 1
    if abs(got - dt) > 1e-12 * dt:
        cortes += 1
    Sl, Psi = cel(); fV.append(1 - Sl / swr)
    if on is None and Psi / tau > 1e-12:
        on = n
    if on is not None and n >= on + 2:
        break
fprev = fV[on - 2]
out = {"ref": ref, "eps_pedido": eps, "N": N, "dt": dt, "dt_tau": dt / tau, "f_star": fs, "passo_fV": h,
       "eps_real": fs / h - math.floor(fs / h), "n_on": on, "n_previsto": math.floor(fs / h) + 1,
       "f_V_on": fV[on - 1], "razao": abs(fV[on - 1] - fs) / h, "K_eq": a / (a - cs * (1 - cw)),
       "K(1-eps)": a / (a - cs * (1 - cw)) * (1 - eps), "cortes": cortes, "cortes_modelo": m.n_cuts}
print(json.dumps(out))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "a3_onset_eps.jsonl"), "a") as f:
    f.write(json.dumps(out) + "\n")
