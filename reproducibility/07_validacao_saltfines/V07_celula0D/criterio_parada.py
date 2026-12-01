# -*- coding: utf-8 -*-
"""V07 - qual criterio de parada do Newton (rtol ou atol) manda na deriva de sal, e o quanto o residuo final se relaciona com ela.

Roda a rodada S0_cgS_omr_cwdecl_tau0.2_d0 (a pior do V07) com o padrao do pacote (L9) e com L13, com um monitor do SNES que
guarda, por solve aceito, a norma inicial ||F0||, a norma final ||Ff|| e o numero de iteracoes. Cruza com a identidade do balanco
discreto (harness_saltfines.newton_counter(residual_identity=True)): deriva de sal do passo = dt * soma(F_Y, F_A, F_Sa).
Grava resultados/solver_tight/criterio_parada.json.

Uso: OMP_NUM_THREADS=1 python criterio_parada.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import casos as CS  # noqa: E402
import harness_saltfines as H  # noqa: E402
from saltfines import Params  # noqa: E402

c = [x for x in CS.lista_casos() if x["id"] == "S0_cgS_omr_cwdecl_tau0.2_d0"][0]


def roda(rtol, atol):
    dt = c["dt"]
    p = Params.legado(domain_length=1.0, mesh_cells=2, c_inlet=1.0, c_s=c["c_s"], omega_0=c["omega_0"], c_g=c["c_g"], c_w=c["c_w"],
               c_e=0.0, sigma_ai=0.0, alpha_diss=0.0, tau_salt=c["tau"], tau_strand=min(0.05, c["tau"] / 4.0),
               dt_init=dt, dt_max=max(dt, 0.01), dt_min=min(1e-7, dt))
    with H.tight_solver(rtol, atol):
        m = H.build_model(p)
    H.set_state(m, **H.residual_brine_state(p, omega=c["omega_r"]))
    cnt = H.newton_counter(m, residual_identity=True)
    hist = []
    cur = []
    m.solver.snes.setMonitor(lambda snes, it, fn: cur.append(float(fn)))
    orig = m.solver.solve

    def solve(*a, **k):
        cur.clear()
        r = orig(*a, **k)
        hist.append((cur[0], cur[-1], len(cur) - 1))
        return r

    m.solver.solve = solve
    n = 0
    t_dry = None
    while True:
        passo = dt if t_dry is None else 0.01
        m.step(passo)
        n += 1
        Sl = m.field("S_l")[int(m.order[0])]
        if t_dry is None and Sl < 1e-9:
            t_dry = m.t
            t_fim = t_dry + max(30 * c["tau"], 3.0)
        if t_dry is not None and m.t >= t_fim - 1e-12:
            break
    inv0 = float(m._inv0["inv_salt"])
    I = cnt["ident"]
    res = np.array([x["res_salt"] for x in I]) / inv0
    f0 = np.array([h[0] for h in hist])
    ff = np.array([h[1] for h in hist])
    its = np.array([h[2] for h in hist])
    tol_r = rtol * f0
    por_rtol = tol_r > atol                       # o criterio que vale em cada solve e o maior entre rtol*F0 e atol
    nz = its > 0
    return {"rtol": rtol, "atol": atol, "solves": len(hist), "salt_err": m.balance_errors()["salt_err"],
            "frac_solves_regidos_por_rtol": float(np.mean(por_rtol)),
            "F0_mediana": float(np.median(f0)), "F0_max": float(f0.max()),
            "Ff_mediana": float(np.median(ff)), "Ff_max": float(ff.max()),
            "Ff_sobre_tolerancia_mediana": float(np.median(ff[nz] / np.maximum(tol_r[nz], atol))) if nz.any() else None,
            "solves_com_Ff_acima_de_atol": float(np.mean(ff > atol)),
            "max_abs_deriva_passo_rel": float(np.abs(res).max()), "soma_deriva_rel": float(res.sum()),
            "soma_pos": float(res[res > 0].sum()), "soma_neg": float(res[res < 0].sum()),
            "correl_deriva_Ff": float(np.corrcoef(np.abs(res), ff)[0, 1])}


def main():
    out = {"caso": c["id"], "niveis": {"L9": roda(1e-9, 1e-11), "L13": roda(1e-13, 1e-13)}}
    json.dump(out, open(os.path.join(CS.RES, "solver_tight", "criterio_parada.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
