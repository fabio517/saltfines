# -*- coding: utf-8 -*-
"""V07 - piso de arredondamento da norma do residuo do Newton (por que atol = 1e-15 nao e atingivel).

Com o patch P3 (harness_saltfines.tight_solver), roda UM passo (o primeiro e um passo na fase umida) do caso
S0_cgS_omr_cwdecl_tau0.2_d0 com rtol = atol = 0 e registra a norma do residuo do SNES a cada iteracao, ate a busca de linha
parar. O menor valor atingido e o piso: o residuo do modelo e (acumulo novo - acumulo velho)/dt - fluxos - fontes, de modo que o
ruido de arredondamento da avaliacao cresce como eps*|Z|*dx/dt. Repete para varios dt. Grava resultados/solver_tight/piso_residuo.json.

Uso: OMP_NUM_THREADS=1 python piso_residuo.py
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


def um_passo(dt, rtol, atol, n_pre=0):
    p = Params.legado(domain_length=1.0, mesh_cells=2, c_inlet=1.0, c_s=c["c_s"], omega_0=c["omega_0"], c_g=c["c_g"], c_w=c["c_w"],
               c_e=0.0, sigma_ai=0.0, alpha_diss=0.0, tau_salt=c["tau"], tau_strand=min(0.05, c["tau"] / 4.0),
               dt_init=dt, dt_max=max(dt, 0.01), dt_min=min(1e-7, dt))
    with H.tight_solver(1e-9, 1e-11):           # aquecimento com o padrao: n_pre passos
        m = H.build_model(p)
    H.set_state(m, **H.residual_brine_state(p, omega=c["omega_r"]))
    for _ in range(n_pre):
        m.step(dt)
    # agora o solver de teste: mesmo problema, tolerancias dadas
    import firedrake as fd
    from saltfines import model as smod
    prob = m.solver._problem
    sp = {**smod.SOLVER_PARAMETERS, "snes_rtol": rtol, "snes_atol": atol, "snes_max_it": 12}
    solver = fd.NonlinearVariationalSolver(prob, solver_parameters=sp)
    hist = []
    solver.snes.setMonitor(lambda snes, it, fn: hist.append(float(fn)))
    m.dt.assign(dt)
    ok = True
    try:
        solver.solve()
    except Exception:                          # noqa: BLE001
        ok = False
    return {"dt": dt, "rtol": rtol, "atol": atol, "passos_antes": n_pre, "convergiu": ok, "normas": hist,
            "piso": min(hist) if hist else None}


def falha(cid, rtol, atol):
    """Reproduz a rodada `cid` com (rtol, atol) ate o Newton falhar (RuntimeError) e, no estado da falha, mede o piso da norma do residuo."""
    cc = [x for x in CS.lista_casos() if x["id"] == cid][0]
    dt, dt_pos = cc["dt"], max(cc["dt"], CS.DT_POS_MIN)
    p = Params.legado(domain_length=1.0, mesh_cells=2, c_inlet=1.0, c_s=cc["c_s"], omega_0=cc["omega_0"], c_g=cc["c_g"], c_w=cc["c_w"],
               c_e=0.0, sigma_ai=0.0, alpha_diss=0.0, tau_salt=cc["tau"], tau_strand=min(0.05, cc["tau"] / 4.0),
               dt_init=dt, dt_max=max(dt, dt_pos), dt_min=min(1e-7, dt))
    with H.tight_solver(rtol, atol):
        m = H.build_model(p)
    H.set_state(m, **H.residual_brine_state(p, omega=cc["omega_r"]))
    i0 = int(m.order[0])
    t_dry, falhou = None, None
    try:
        while True:
            m.step(dt if t_dry is None else dt_pos)
            if t_dry is None and m.field("S_l")[i0] < 1e-9:
                t_dry = m.t
                t_fim = t_dry + max(CS.POST_TAUS * cc["tau"], CS.POST_MIN)
            if t_dry is not None and m.t >= t_fim - 1e-12:
                break
    except RuntimeError as e:
        falhou = str(e)
    out = {"id": cid, "rtol": rtol, "atol": atol, "falha": falhou, "t": float(m.t), "t_dry": t_dry, "n_cuts": int(m.n_cuts)}
    if falhou:
        import firedrake as fd
        from saltfines import model as smod
        testes = []
        for dtt in (dt_pos, dt_pos / 8):
            for rt, at in ((0.0, 0.0), (rtol, atol), (rtol, 1e-12), (1e-9, 1e-11)):
                sp = {**smod.SOLVER_PARAMETERS, "snes_rtol": rt, "snes_atol": at, "snes_max_it": 12}
                solver = fd.NonlinearVariationalSolver(m.solver._problem, solver_parameters=sp)
                hist = []
                solver.snes.setMonitor(lambda snes, it, fn: hist.append(float(fn)))
                m.Z.assign(m.Z_old)
                m.dt.assign(dtt)
                try:
                    solver.solve()
                    ok = True
                except Exception:               # noqa: BLE001
                    ok = False
                testes.append({"dt": dtt, "rtol": rt, "atol": at, "convergiu": ok, "normas": hist, "piso": min(hist) if hist else None})
        out["testes"] = testes
    return out


def main():
    f = falha("S1co2_cg0_om0_cwaq_tau0.003_d0", 1e-12, 1e-13)
    json.dump(f, open(os.path.join(CS.RES, "solver_tight", "falha_L12_S1co2_tau0.003.json"), "w"), indent=1)
    print("falha L12:", f["falha"], "t =", f["t"])
    for r in f.get("testes", []):
        print(f"  dt={r['dt']:.3g} rtol={r['rtol']:g} atol={r['atol']:g}: convergiu {r['convergiu']} piso {r['piso']:.2e} normas {['%.1e' % x for x in r['normas']]}")
    out = []
    for dt in (0.01, 1e-3, c["dt"] / 4, 1e-4):
        for n_pre in (0, 300):
            out.append(um_passo(dt, 0.0, 0.0, n_pre))
    # as tolerancias em disputa, no primeiro passo com dt = dt0 da rodada pior
    tol = []
    for rt, at in ((1e-9, 1e-11), (1e-11, 1e-13), (1e-13, 1e-13), (1e-13, 1e-14), (1e-13, 1e-15)):
        for dt in (c["dt"], c["dt"] / 4):
            r = um_passo(dt, rt, at, 0)
            tol.append({k: r[k] for k in ("dt", "rtol", "atol", "convergiu", "normas")})
    json.dump({"caso": c["id"], "sem_tolerancia": out, "com_tolerancia": tol,
               "nota": "normas = ||F|| (norma 2 do residuo escalado por equacao) em cada iteracao do SNES; piso = menor valor"},
              open(os.path.join(CS.RES, "solver_tight", "piso_residuo.json"), "w"), indent=1)
    for r in out:
        print(f"dt={r['dt']:.3g} pre={r['passos_antes']}: piso {r['piso']:.2e}  normas {['%.1e' % x for x in r['normas']]}")
    for r in tol:
        print(f"rtol {r['rtol']:g} atol {r['atol']:g} dt {r['dt']:.3g}: convergiu {r['convergiu']}")


if __name__ == "__main__":
    main()
