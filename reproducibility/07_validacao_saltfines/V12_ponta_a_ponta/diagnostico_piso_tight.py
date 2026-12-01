# -*- coding: utf-8 -*-
"""V12 - por que B_S3 nao completa com snes_rtol = snes_atol = 1e-13 (L13): piso de arredondamento da norma do residuo.

Repete B_S3 (800 celulas, protocolo v3) com o patch P3 (rtol = atol = 1e-13) ate o Newton falhar (o Model corta o passo ate
dt < dt_min e levanta RuntimeError). No estado em que falhou, resolve de novo, a partir de Z_old, com rtol = atol = 0
(o SNES para pela busca de linha) e registra a norma ||F|| a cada iteracao: o menor valor e o piso. Depois testa
(rtol, atol) em {(1e-13,1e-13), (1e-11,1e-13), (1e-11, 1e-12), (1e-9, 1e-11)} nesse mesmo estado e passo.
Grava resultados/solver_tight/piso_B_S3.json.

Uso: OMP_NUM_THREADS=1 python diagnostico_piso_tight.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import roda_saltfines as R  # noqa: E402
import harness_saltfines as H  # noqa: E402
import firedrake as fd  # noqa: E402
from saltfines import model as smod  # noqa: E402

TAG = "B_S3"


def main():
    conj, prot, N, tetoL = R.catalogo()[TAG]
    ov, exp = R.conjunto(conj)
    p = R.params_base(dict(ov))
    alvos = [0.02 * k for k in range(1, 18)] + [0.35, 0.36, 0.38, 0.40, 0.42]
    with H.tight_solver(1e-13, 1e-13):
        m = H.build_model(p)
    out = {"tag": TAG, "N": int(p.mesh_cells), "falha": None}
    try:
        for alvo in alvos:
            m.advance_to_pvi(alvo)
    except RuntimeError as e:
        out["falha"] = {"mensagem": str(e), "t": float(m.t), "pvi": float(m.t * p.pvi_scale), "n_steps": int(m.n_steps),
                        "n_cuts": int(m.n_cuts), "dt_tentado_inicial": float(m.dt_next)}
    print(out)
    if out["falha"] is None:
        json.dump(out, open(os.path.join(AQUI, "resultados", "solver_tight", "piso_B_S3.json"), "w"), indent=1)
        return
    # estado de Z_old; dt de teste: o dt_next do passo falho e depois valores menores
    prob = m.solver._problem
    res = []
    for dt in (0.02, 0.005, 1e-3, 1e-4):
        for (rt, at) in ((0.0, 0.0), (1e-13, 1e-13), (1e-11, 1e-13), (1e-11, 1e-12), (1e-9, 1e-11)):
            sp = {**smod.SOLVER_PARAMETERS, "snes_rtol": rt, "snes_atol": at, "snes_max_it": 15}
            solver = fd.NonlinearVariationalSolver(prob, solver_parameters=sp)
            hist = []
            solver.snes.setMonitor(lambda snes, it, fn: hist.append(float(fn)))
            m.Z.assign(m.Z_old)
            m.dt.assign(dt)
            ok = True
            try:
                solver.solve()
            except Exception:                              # noqa: BLE001
                ok = False
            res.append({"dt": dt, "rtol": rt, "atol": at, "convergiu": ok, "normas": hist,
                        "piso": min(hist) if hist else None})
            print(f"dt={dt:g} rtol={rt:g} atol={at:g}: convergiu {ok}, piso {min(hist):.2e}, normas {['%.1e' % x for x in hist]}", flush=True)
    out["testes"] = res
    json.dump(out, open(os.path.join(AQUI, "resultados", "solver_tight", "piso_B_S3.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
